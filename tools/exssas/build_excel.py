"""Compile the optional EXSSAS launcher into a separately owned Excel copy."""
import argparse,hashlib,json,shutil,re
from pathlib import Path
import win32com.client,win32gui,win32process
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


def main():
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--source',type=Path,required=True);p.add_argument('--out',type=Path,required=True);p.add_argument('--input-workbook',type=Path);p.add_argument('--trial',type=Path);p.add_argument('--interval-tolerance',type=float);a=p.parse_args()
    root=Path(__file__).resolve().parents[2];a.out.mkdir(parents=True,exist_ok=False)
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
        for path in [root/'vba_src/BEM_EXSSAS.bas',root/'vba_src/ThisWorkbook.vba']:
            text=path.read_text(encoding='utf-8-sig');name='ThisWorkbook' if path.name=='ThisWorkbook.vba' else re.search(r'Attribute VB_Name = "([^"]+)"',text)[1]
            try:component=book.VBProject.VBComponents(name)
            except Exception:
                component=book.VBProject.VBComponents.Add(2 if path.suffix=='.cls' else 1);component.Name=name
            body=code(text);module=component.CodeModule
            if module.CountOfLines:module.DeleteLines(1,module.CountOfLines)
            module.AddFromString(body);expected[name]=body
        control=app.VBE.CommandBars.FindControl(1,578)
        if control.Enabled:control.Execute()
        if app.VBE.CommandBars.FindControl(1,578).Enabled:raise RuntimeError('VBA compilation failed')
        app.Run("'"+book.Name+"'!BEMEXSSASSetup");sheet=book.Worksheets('EXSSAS安全率')
        assert list(app.Run("'"+book.Name+"'!BEMEXSSASNumber",'1.25e-2'))==[True,.0125]
        for text in ['NaN','1.2garbage','1e999']:
            assert not app.Run("'"+book.Name+"'!BEMEXSSASNumber",text)[0]
        if a.input_workbook:sheet.Range('C6').Value2=str(a.input_workbook.resolve())
        # Exercise actual Workbook_SheetChange invalidation on the owned copy.
        sheet.Range('C19').Value2=99;app.EnableEvents=True;sheet.Range('C8').Value2=5000
        assert sheet.Range('C19').Value2 is None
        sheet.Range('C8').Value2=10000
        sheet.Range('C19').Value2=99;sheet.Range('C5').Value2='davis'
        assert sheet.Range('C19').Value2 is None
        sheet.Range('C5').Value2='direct'
        sheet.Range('C19').Value2=99;sheet.Range('D10').Value2=.015
        assert sheet.Range('C19').Value2 is None
        sheet.Range('D10').Value2=.005;app.EnableEvents=False
        if a.trial:
            import sys
            sys.path.insert(0,str(root/'source/elastic_bem_unified'))
            from exssas_ground import read_ground
            from run_plastic import interval_estimate
            from excel_runner import write_summary
            ground=read_ground(a.input_workbook);result=json.loads((a.trial/'result.json').read_text())
            assert result['status'] in ['CONVERGED_FIXED_STRENGTH_TRIAL','CONVERGED_CONTINUUM_ESTIMATE','CONVERGED_SRM_ESTIMATE'] and result['last_accepted_factor']==2
            assert ground['source']['sha256']==result['source_sha256']
            flow=result.get('flow_model','direct');tolerance=a.interval_tolerance if a.interval_tolerance is not None else result.get('requested_interval_tolerance',.005)
            interval=interval_estimate(ground,result['strength_factor'],tolerance,flow);assert interval
            result.update(status='CONVERGED_SRM_ESTIMATE' if result['status']=='CONVERGED_SRM_ESTIMATE' else 'CONVERGED_CONTINUUM_ESTIMATE',safety_factor_interval=interval,requested_interval_tolerance=tolerance)
            result['estimate_postprocessing']=dict(original_status=json.loads((a.trial/'result.json').read_text())['status'],original_result_sha256=hashlib.sha256((a.trial/'result.json').read_bytes()).hexdigest(),method='Existing accepted full-load state plus analytical surface upper; preserve the recorded loading/strength protocol; no new nonlinear solve.')
            evidence=a.out/'calculated_trial';evidence.mkdir()
            shutil.copy2(a.trial/'model.json',evidence/'model.json')
            if (a.trial/'baseline_input').exists():shutil.copytree(a.trial/'baseline_input',evidence/'baseline_input')
            (evidence/'result.json').write_text(json.dumps(result,indent=2),encoding='utf8')
            write_summary(evidence,result)
            # Match the audited uniform h=3 m / A=40 m^2 trial.
            sheet.Range('C13').Value2=40;sheet.Range('C14').Value2=6000;sheet.Range('C15').Value2=0
            sheet.Range('C5').Value2=flow;sheet.Range('C10').Value2=result['strength_factor']
            sheet.Range('D10').Value2=tolerance
            key=''.join((format(sheet.Cells(i,3).Value2,'.15g') if isinstance(sheet.Cells(i,3).Value2,(int,float)) else str(sheet.Cells(i,3).Value2 or ''))+'\n' for i in range(5,16))
            key+=format(tolerance,'.15g')+'\n'
            sheet.Range('Z1').Value2=key;sheet.Range('Z2').Value2='calculated_trial'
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
        sheet.Activate();sheet.Range('B2').Select();book.Save();book.Close(False)
        if a.trial:
            relocated=a.out/'relocation_check';relocated.mkdir()
            shutil.copy2(target,relocated/target.name);shutil.copytree(evidence,relocated/evidence.name)
            moved=app.Workbooks.Open(str((relocated/target.name).resolve()),UpdateLinks=0)
            app.Run("'"+moved.Name+"'!BEMEXSSASRefresh")
            assert abs(moved.Worksheets('EXSSAS安全率').Range('C19').Value2-interval['estimate'])<1e-12
            assert moved.Worksheets('EXSSAS安全率').Range('C24').Value2==str((relocated/evidence.name).resolve())
            moved.Close(False)
    finally:
        for book in list(app.Workbooks):book.Close(False)
        app.Quit()
    assert hashlib.sha256(a.source.read_bytes()).hexdigest()==source_hash
    from oletools.olevba import VBA_Parser
    parser=VBA_Parser(str(target))
    try:
        embedded={Path(name).stem:body for _,_,name,body in parser.extract_macros()}
        for name,body in expected.items():assert normalized(embedded[name])==normalized(body),name
    finally:parser.close()
    report=dict(passed=True,compile_passed=True,source_modules=len(expected),input_invalidation_passed=True,
                summary_readback_passed=bool(a.trial),relocated_summary_readback_passed=bool(a.trial),invalid_number_rejections=3,source_sha256=source_hash,workbook_sha256=hashlib.sha256(target.read_bytes()).hexdigest())
    (a.out/'build.json').write_text(json.dumps(report,indent=2),encoding='utf8');print(json.dumps(report))


if __name__=='__main__':main()
