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
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--source',type=Path,required=True);p.add_argument('--out',type=Path,required=True);p.add_argument('--input-workbook',type=Path);p.add_argument('--trial',type=Path);a=p.parse_args()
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
        if a.input_workbook:sheet.Range('C6').Value2=str(a.input_workbook.resolve())
        # Exercise actual Workbook_SheetChange invalidation on the owned copy.
        sheet.Range('C19').Value2=99;app.EnableEvents=True;sheet.Range('C8').Value2=5000
        assert sheet.Range('C19').Value2 is None
        sheet.Range('C8').Value2=10000;app.EnableEvents=False
        if a.trial:
            import sys
            sys.path.insert(0,str(root/'source/elastic_bem_unified'))
            from exssas_ground import read_ground
            from run_plastic import interval_estimate
            from excel_runner import summary
            ground=read_ground(a.input_workbook);result=json.loads((a.trial/'result.json').read_text())
            assert result['status']=='CONVERGED_FIXED_STRENGTH_TRIAL' and result['last_accepted_factor']==2
            assert ground['source']['sha256']==result['source_sha256']
            interval=interval_estimate(ground,result['strength_factor'],.005);assert interval
            result.update(status='CONVERGED_CONTINUUM_ESTIMATE',safety_factor_interval=interval)
            evidence=a.out/'calculated_trial';evidence.mkdir()
            (evidence/'result.json').write_text(json.dumps(result,indent=2),encoding='utf8')
            (evidence/'excel_summary.tsv').write_text(''.join(str(k)+'\t'+('' if v is None else str(v))+'\n' for k,v in summary(result).items()),encoding='utf-16')
            # Match the audited uniform h=3 m / A=40 m^2 trial.
            sheet.Range('C13').Value2=40;sheet.Range('C14').Value2=6000;sheet.Range('C15').Value2=0
            key=''.join((format(sheet.Cells(i,3).Value2,'.15g') if isinstance(sheet.Cells(i,3).Value2,(int,float)) else str(sheet.Cells(i,3).Value2 or ''))+'\n' for i in range(6,16))
            sheet.Range('Z1').Value2=key;sheet.Range('Z2').Value2=str(evidence.resolve())
            app.Run("'"+book.Name+"'!BEMEXSSASRefresh")
            assert abs(sheet.Range('C19').Value2-interval['estimate'])<1e-12
            assert sheet.Range('C18').Value2=='CONVERGED_CONTINUUM_ESTIMATE'
        # Full source read-back before save, plus source file hash in the record.
        for name,body in expected.items():
            module=book.VBProject.VBComponents(name).CodeModule
            actual=code(module.Lines(1,module.CountOfLines)) if module.CountOfLines else ''
            if normalized(actual)!=normalized(body):
                import difflib
                (a.out/'source_difference.txt').write_text('\n'.join(difflib.unified_diff(body.splitlines(),actual.splitlines(),fromfile=name+' source',tofile=name+' embedded')),encoding='utf8')
                raise AssertionError(name)
        sheet.Activate();sheet.Range('B2').Select();book.Save();book.Close(False)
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
                summary_readback_passed=bool(a.trial),source_sha256=source_hash,workbook_sha256=hashlib.sha256(target.read_bytes()).hexdigest())
    (a.out/'build.json').write_text(json.dumps(report,indent=2),encoding='utf8');print(json.dumps(report))


if __name__=='__main__':main()
