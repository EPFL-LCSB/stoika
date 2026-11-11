import sys
from pathlib import Path
import pytest
sys.path.insert(0,str(Path(__file__).resolve().parents[2]/'scripts/census'))
sys.path.insert(0,str(Path(__file__).resolve().parent))
from census_smt_audit_fast import audit
from census_smt_translation_audit import audit as original
from test_smt_translation_audit import spec,text


def test_indexed_lookup_preserves_the_independent_assertion_audit():
    assert audit(spec(),text())==original(spec(),text())


def test_indexed_audit_rejects_coefficient_corruption_and_undeclared_use():
    with pytest.raises(ValueError,match='assertions differ'):
        audit(spec(),text().replace('1.0 3.0','1.0 2.0'))
    with pytest.raises(ValueError,match='declaration'):
        audit(spec(),text().replace('(declare-const a_0 Bool)',''))
