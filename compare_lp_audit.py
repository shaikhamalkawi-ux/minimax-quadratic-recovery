"""The reduced input archive changes two provenance fields, not numerical results."""
import json,sys
from pathlib import Path
expected=json.loads(Path(sys.argv[1]).read_text()); actual=json.loads(Path(sys.argv[2]).read_text())
for k in ('baseline_sha256','manifest_checks'):
    assert k in expected and k in actual
    print(k, 'original:',expected.pop(k),'repackaged:',actual.pop(k))
assert expected==actual, 'LP numerical/semantic audit differs from archived result'
print('LP audit parity (excluding two documented packaging fields): PASS')
