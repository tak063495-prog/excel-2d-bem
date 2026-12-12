"""Small native feature regressions on a private, read-only Excel instance."""
from contextlib import contextmanager
from datetime import date
import json
import win32com.client
from verify_fmm import BOOK, OUT


@contextmanager
def session(filename):
    results = []

    def passed(test, **detail):
        results.append(dict(test=test, status="PASS", detail=detail))
        print("PASS", test, detail, flush=True)

    win32com.client.gencache.GetClassForCLSID = lambda _: None
    app = win32com.client.DispatchEx("Excel.Application")
    app.Visible = app.DisplayAlerts = app.EnableEvents = False
    app.AutomationSecurity = 1
    book = None
    try:
        book = app.Workbooks.Open(str(BOOK), 0, True)
        app.EnableEvents = True
        yield app, book, passed
    finally:
        if book is not None:
            book.Close(False)
        app.Quit()
    assert results
    (OUT / filename).write_text(
        json.dumps(dict(verified_on=date.today().isoformat(), all_passed=True, tests=results),
                   ensure_ascii=False, indent=2), encoding="utf-8", newline="\n")
