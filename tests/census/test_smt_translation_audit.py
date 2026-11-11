from pathlib import Path
import sys
import pytest
sys.path.insert(0, str(Path(__file__).resolve().parents[2] / 'scripts/census'))
from census_smt_translation_audit import audit


def spec():
    return {'real_names': ['R'], 'active_names': ['R'], 'sha256': 'control',
            'assertions': [['ge', ['var', 'R'], ['num', 1, 3]],
                           ['iff', ['boolvar', 'R'], ['eq', ['var', 'R'], ['num', 1, 3]]]]}


def text():
    return '''(declare-fun v_0 () Real) (declare-const a_0 Bool)
    (assert (let ((x (/ 1.0 3.0))) (<= x v_0)))
    (assert (= (= (/ 1 3) v_0) a_0)) (check-sat)'''


def test_equivalent_serializations_and_let_bindings():
    assert audit(spec(), text())['assertions_checked'] == 2


def test_bound_or_sort_corruption_cannot_pass():
    with pytest.raises(ValueError, match='assertions differ'):
        audit(spec(), text().replace('1.0 3.0', '1.0 2.0'))
    with pytest.raises(ValueError, match='sort'):
        audit(spec(), text().replace('() Real', '() Int'))
