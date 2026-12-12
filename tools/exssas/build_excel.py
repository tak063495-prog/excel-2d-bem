"""Compile the optional EXSSAS launcher into a separately owned Excel copy."""
import argparse,hashlib,json,math,shutil,re
from pathlib import Path
from decimal import Decimal


def code(text):
    lines=text.splitlines()
    if lines and lines[0].startswith('VERSION '):
        lines=lines[next(i for i,x in enumerate(lines) if x.startswith('Attribute VB_Name')):]
    return '\n'.join(x.rstrip() for x in lines if not x.startswith('Attribute VB_')).strip()


def normalized(text):
    # VBE changes identifier case and the spelling of numeric literals, e.g.
    # 1E-12 -> 0.000000000001. Preserve literal strings and comments exactly.
    number=re.compile(r'(?<![a-z0-9_])(?:\d+(?:\.\d*)?|\.\d+)(?:e[+-]?\d+)?([#&!@%]?)(?![a-z0-9_])')
    def token(match):
        suffix=match[1];value=match[0][:-len(suffix)] if suffix else match[0]
        number=Decimal(value)
        kind={'#':'double','!':'single','@':'currency','%':'integer','&':'long'}.get(suffix)
        if kind is None:
            kind='double' if '.' in value or 'e' in value or number>2147483647 else 'long' if number>32767 else 'integer'
        return format(number.normalize(),'f')+'{'+kind+'}'
    return '\n'.join(''.join(part if part.startswith(('"',"'")) else number.sub(token,part.lower())
                            for part in re.split(r'("(?:[^"]|"")*"|\'.*$)',line)) for line in code(text).splitlines())


def saved_trial(trial, ground, tolerance_override=None):
    from run_plastic import continuum_model, interval_estimate
    from elasticbem.elastoplastic import coupled_model_signature
    from elasticbem.precision import json_safe

    original = (trial/'result.json').read_bytes()
    result = json.loads(original)
    model = json.loads((trial/'model.json').read_bytes())
    status = result.get('status')
    if status not in ('CONVERGED_FIXED_STRENGTH_TRIAL', 'CONVERGED_CONTINUUM_ESTIMATE', 'CONVERGED_SRM_ESTIMATE') or result.get('last_accepted_factor') != 2:
        raise ValueError('A converged full-load trial is required')
    if ground['source']['sha256'] != result['source_sha256']:
        raise ValueError('Saved trial source hash differs from the EXSSAS workbook')
    if model.get('coupling_mode') != 'prescribed_pressure' or not model.get('regions'):
        raise ValueError('A saved prescribed-pressure continuum model is required')
    state = result.get('accepted_state', {})
    if (state.get('factors', [None])[-1:] != [2] or
            state.get('signature') != coupled_model_signature(model)):
        raise ValueError('The saved model does not match the accepted full-load state')
    factor = result['strength_factor']
    flow = result.get('flow_model', 'direct')
    tolerance = tolerance_override if tolerance_override is not None else result.get('requested_interval_tolerance', .005)
    interval = interval_estimate(ground, factor, tolerance, flow)
    if interval is None:
        raise ValueError('Saved trial does not establish an estimate within the requested width')
    settings = result.get('run_settings')
    if settings is not None:
        if settings.get('flow') != flow or json_safe(continuum_model(ground, factor=factor, **settings)) != model:
            raise ValueError('Recorded run settings do not reproduce the saved model')
        band = settings['surface_band']
        if band:
            surface = f"表層帯：材料 {', '.join(map(str, band['layers']))}、深さ {band['depth']:g} m"
        else:
            surface = '表層帯なし'
        if settings['surface_spacing'] is not None:
            surface += f"。追加境界細分 {settings['surface_spacing']:g} m"
    else:
        # Legacy model files store the generated cells and panels, so the
        # discretization limits used to generate them cannot be inferred.
        materials = [r['material'] for r in model['regions']]
        if any(m['E'] != materials[0]['E'] or m['nu'] != materials[0]['nu'] for m in materials):
            raise ValueError('The Excel sheet requires a uniform E and Poisson ratio')
        if any(m.get('zero_psi_tension_apex', False) != (flow == 'direct') for m in materials):
            raise ValueError('Reported flow law does not match the saved model')
        settings = dict(young=materials[0]['E'], poisson=materials[0]['nu'],
                        max_unknowns=model['nonlinear']['max_unknowns'],
                        memory_mb=model['solver']['memory_mb'])
        band = None
        surface = '旧形式の保存試行。空欄の分割条件は生成時の設定値が未記録'
    cells = dict(C5=flow, C8=settings['young'], C9=settings['poisson'], C10=factor,
                 C11=settings.get('spacing'), C12=settings.get('cell_area'),
                 C13=(settings['cohesionless_area'] or 0) if 'cohesionless_area' in settings else None,
                 C14=settings['max_unknowns'],
                 C15=band['area'] if band else (0 if 'surface_band' in settings else None),
                 D13=(band['layers'][0] if len(band['layers']) == 1 else None) if band else 1,
             D15=band['depth'] if band else .1,
             D10=tolerance, C29=f"{surface}。メモリ予算 {settings['memory_mb']:g} MB。")
    for layer, props in settings.get('layer_materials', {}).items():
        for prop, col in [('E', 'G'), ('nu', 'H'), ('psi_deg', 'I')]:
            if prop in props:
                cells[f'{col}{4+int(layer)}'] = props[prop]
    if not all(math.isfinite(cells[k]) for k in ('C8', 'C9', 'C14', 'D10')):
        raise ValueError('Non-finite material or solver settings')
    result.update(status='CONVERGED_SRM_ESTIMATE' if status=='CONVERGED_SRM_ESTIMATE' else 'CONVERGED_CONTINUUM_ESTIMATE',
                  safety_factor_interval=interval, safety_factor_estimate=interval['estimate'],
                  requested_interval_tolerance=tolerance)
    result['estimate_postprocessing']=dict(original_status=status,original_result_sha256=hashlib.sha256(original).hexdigest(),
        method='Existing accepted full-load state plus analytical surface upper; preserve the recorded loading/strength protocol; no new nonlinear solve.')
    return result,cells


def main():
    import sys
    import win32com.client,win32gui,win32process

    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--source',type=Path,required=True);p.add_argument('--out',type=Path,required=True);p.add_argument('--input-workbook',type=Path);p.add_argument('--trial',type=Path);p.add_argument('--interval-tolerance',type=float);a=p.parse_args()
    root=Path(__file__).resolve().parents[2]
    if a.trial:
        if a.input_workbook is None:p.error('--trial requires --input-workbook')
        sys.path.insert(0,str(root/'source/elastic_bem_unified'))
        from exssas_ground import read_ground
        from excel_runner import write_summary
        result,cells=saved_trial(a.trial,read_ground(a.input_workbook),a.interval_tolerance)
        interval=result['safety_factor_interval']
    a.out.mkdir(parents=True,exist_ok=False)
    source_hash=hashlib.sha256(a.source.read_bytes()).hexdigest();target=a.out/'Elastic_BEM_EXSSAS.xlsm';shutil.copy2(a.source,target)
    existing=set()
    def window(hwnd,_):
        if win32gui.GetClassName(hwnd)=='XLMAIN':existing.add(win32process.GetWindowThreadProcessId(hwnd)[1])
        return True
    win32gui.EnumWindows(window,None)
    win32com.client.gencache.GetClassForCLSID=lambda _:None
    app=win32com.client.DispatchEx('Excel.Application');pid=win32process.GetWindowThreadProcessId(app.Hwnd)[1]
    if pid in existing:raise RuntimeError('No separate Excel process was created')
    (a.out/'excel_owner.json').write_text(json.dumps(dict(pid=pid,preexisting_pids=sorted(existing),owned_separate_instance=True)),encoding='utf8')
    app.Visible=False;app.DisplayAlerts=False;app.EnableEvents=False;app.AutomationSecurity=1
    expected={}
    try:
        book=app.Workbooks.Open(str(target.resolve()),UpdateLinks=0)
        for component in book.VBProject.VBComponents:
            module=component.CodeModule
            expected[component.Name]=code(module.Lines(1,module.CountOfLines)) if module.CountOfLines else ''
        # Preserve the retained native solver verbatim. Only the scoped launcher
        # and its input-change event are new; reimporting unrelated modules can
        # cause VBE to round long decimal literals in those original sources.
        for path in [root/'vba_src/BEM_EXSSAS.bas', root/'tools/exssas/BEM_Advanced.bas',
                     root/'vba_src/ThisWorkbook.vba']:
            text=path.read_text(encoding='utf-8-sig');name='ThisWorkbook' if path.name=='ThisWorkbook.vba' else re.search(r'Attribute VB_Name = "([^"]+)"',text)[1]
            if path.name == 'ThisWorkbook.vba':
                event = Path(__file__).with_name('workbook_event.vba').read_text(encoding='utf8')
                if text.count('    End Select') != 1:
                    raise ValueError('Unexpected Workbook_SheetChange structure')
                text = text.replace('    End Select', event + '    End Select')
            try:component=book.VBProject.VBComponents(name)
            except Exception:
                component=book.VBProject.VBComponents.Add(2 if path.suffix=='.cls' else 1);component.Name=name
            body=code(text);module=component.CodeModule
            if module.CountOfLines:module.DeleteLines(1,module.CountOfLines)
            module.AddFromString(body);expected[name]=body
        sys.path.insert(0, str(root))
        from update_workbook import compile_project, remove_build_metadata
        compile_project(app, book)
        if app.VBE.CommandBars.FindControl(1,578).Enabled:raise RuntimeError('VBA compilation failed')
        app.Run("'"+book.Name+"'!BEMEXSSASSetup");sheet=book.Worksheets('EXSSAS安全率')
        app.Run("'"+book.Name+"'!SetupAdvanced")
        advanced = book.Worksheets("解析ツール")
        assert advanced.Range("E4").Value2 == "基礎と地盤の BEM 連成"
        assert "python.exe" in app.Run("'"+book.Name+"'!API_AdvancedRun")
        app.EnableEvents = True
        advanced.Range("E14").Value2 = 5
        advanced.Range("E4").Value2 = "自由水面"
        assert advanced.Range("E14").Value2 is None
        advanced.Range("E4").Value2 = "基礎と地盤の BEM 連成"
        app.EnableEvents = False
        assert list(app.Run("'"+book.Name+"'!BEMEXSSASNumber",'1.25e-2'))==[True,.0125]
        for text in ['NaN','1.2garbage','1e999']:
            assert not app.Run("'"+book.Name+"'!BEMEXSSASNumber",text)[0]
        # Test the VBA checksum with a file that crosses the streaming buffer.
        # No third-party inputs or external solver process are needed.
        import tempfile
        with tempfile.TemporaryDirectory(dir=a.out) as scratch:
            from excel_runner import write_summary
            directory = Path(scratch).resolve()
            sample = directory/'原本.xlsm'
            sample.write_bytes(bytes(range(256))*257)
            digest = hashlib.sha256(sample.read_bytes()).hexdigest()
            assert app.Run("'"+book.Name+"'!EXSourceHash",str(sample)) == digest
            sheet.Range('C6').Value2 = str(sample)
            sheet.Range('Z1').Value2 = app.Run("'"+book.Name+"'!BEMEXSSASInputKey")
            sheet.Range('Z2').Value2 = str(directory)
            sheet.Range('Z3').Value2 = 'RUNNING'
            sheet.Range('Z4').Value2 = 2147483647
            app.Run("'"+book.Name+"'!BEMEXSSASRefresh")
            assert sheet.Range('Z3').Value2 == 'FAILED'
            write_summary(directory, dict(status='CONVERGED_FIXED_STRENGTH_TRIAL',source_sha256=digest))
            app.Run("'"+book.Name+"'!BEMEXSSASRefresh")
            assert sheet.Range('Z3').Value2 == 'FINISHED'
            sample.write_bytes(b'changed')
            app.Run("'"+book.Name+"'!BEMEXSSASRefresh")
            assert sheet.Range('Z3').Value2 == 'STALE' and sheet.Range('C19').Value2 is None
            sheet.Range('Z1:Z4').ClearContents()
            sheet.Range('C6').ClearContents()
            sheet.Range('C18:C25').ClearContents()
            sheet.Range('C18').Value2 = '未解析'
        if a.input_workbook:sheet.Range('C6').Value2=str(a.input_workbook.resolve())
        # Exercise actual Workbook_SheetChange invalidation on the owned copy.
        sheet.Range('C19').Value2=99;app.EnableEvents=True;sheet.Range('C8').Value2=5000
        assert sheet.Range('C19').Value2 is None
        sheet.Range('C8').Value2=10000
        for address in ('D13', 'D15', 'G5', 'H6', 'I24'):
            previous=sheet.Range(address).Value2
            sheet.Range('C19').Value2=99;sheet.Range(address).Value2=2
            assert sheet.Range('C19').Value2 is None
            sheet.Range(address).Value2=previous
        sheet.Range('G5').Value2=18000
        sheet.Range('I24').Value2=4
        args=app.Run("'"+book.Name+"'!EXLayerArgs")
        assert args.strip()=='--layer 1,18000,, --layer 20,,,4', args
        sheet.Range('G5:I24').ClearContents()
        sheet.Range('C19').Value2=99;sheet.Range('C5').Value2='davis'
        assert sheet.Range('C19').Value2 is None
        sheet.Range('C5').Value2='direct'
        sheet.Range('C19').Value2=99;sheet.Range('D10').Value2=.015
        assert sheet.Range('C19').Value2 is None
        sheet.Range('D10').Value2=.005;app.EnableEvents=False
        if a.trial:
            evidence=a.out/'calculated_trial';evidence.mkdir()
            shutil.copy2(a.trial/'model.json',evidence/'model.json')
            if (a.trial/'baseline_input').exists():shutil.copytree(a.trial/'baseline_input',evidence/'baseline_input')
            (evidence/'result.json').write_text(json.dumps(result,indent=2),encoding='utf8')
            write_summary(evidence,result)
            for address,value in cells.items():
                sheet.Range(address).Value2=value
            sheet.Rows(29).AutoFit()
            sheet.Range('Z1').Value2=app.Run("'"+book.Name+"'!BEMEXSSASInputKey")
            sheet.Range('Z2').Value2='calculated_trial'
            app.Run("'"+book.Name+"'!BEMEXSSASRefresh")
            assert abs(sheet.Range('C19').Value2-interval['estimate'])<1e-12
            assert sheet.Range('C18').Value2==result['status']
            sheet.Range('C24').Value2='calculated_trial (このブックと同じフォルダ)'
        # Full source read-back before save, plus source file hash in the record.
        for name,body in expected.items():
            module=book.VBProject.VBComponents(name).CodeModule
            actual=code(module.Lines(1,module.CountOfLines)) if module.CountOfLines else ''
            if normalized(actual)!=normalized(body):
                import difflib
                (a.out/'source_difference.txt').write_text('\n'.join(difflib.unified_diff(body.splitlines(),actual.splitlines(),fromfile=name+' source',tofile=name+' embedded')),encoding='utf8')
                raise AssertionError(name)
        if a.trial:
            sheet.Activate();sheet.Range('B2').Select()
        else:
            advanced.Activate();advanced.Range('E4').Select()
        book.Save();book.Close(False)
        if a.trial:
            relocated=a.out/'relocation_check';relocated.mkdir()
            shutil.copy2(target,relocated/target.name);shutil.copytree(evidence,relocated/evidence.name)
            moved=app.Workbooks.Open(str((relocated/target.name).resolve()),UpdateLinks=0)
            app.Run("'"+moved.Name+"'!BEMEXSSASRefresh")
            reopened=moved.Worksheets('EXSSAS安全率')
            assert abs(reopened.Range('C19').Value2-interval['estimate'])<1e-12
            assert reopened.Range('C24').Value2==str((relocated/evidence.name).resolve())
            assert all(reopened.Range(address).Value2==value for address,value in cells.items())
            moved.Close(False)
    finally:
        for book in list(app.Workbooks):book.Close(False)
        app.Quit()
    assert hashlib.sha256(a.source.read_bytes()).hexdigest()==source_hash
    remove_build_metadata(target)
    from oletools.olevba import VBA_Parser
    parser=VBA_Parser(str(target))
    try:
        embedded={Path(name).stem:body for _,_,name,body in parser.extract_macros()}
        for name,body in expected.items():assert normalized(embedded[name])==normalized(body),name
    finally:parser.close()
    report=dict(passed=True,compile_passed=True,source_modules=len(expected),input_invalidation_passed=True,
                clean_inputs=a.input_workbook is None and a.trial is None,
                launcher_sources={p.name:hashlib.sha256(p.read_bytes()).hexdigest() for p in
                                  [root/'vba_src/BEM_EXSSAS.bas', root/'tools/exssas/BEM_Advanced.bas',
                                   root/'tools/exssas/workbook_event.vba']},
                summary_readback_passed=bool(a.trial),relocated_summary_readback_passed=bool(a.trial),invalid_number_rejections=3,source_sha256=source_hash,workbook_sha256=hashlib.sha256(target.read_bytes()).hexdigest())
    (a.out/'build.json').write_text(json.dumps(report,indent=2),encoding='utf8');print(json.dumps(report))


if __name__=='__main__':main()
