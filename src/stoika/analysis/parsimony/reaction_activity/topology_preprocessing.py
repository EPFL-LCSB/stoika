"""Former location of :mod:`stoika.analysis.topology`, kept so existing imports work.

The module object is the same: importing this path returns
:mod:`stoika.analysis.topology` itself, so attribute access and
monkeypatching behave exactly as before.
"""
import sys

from stoika.analysis import topology as _moved

sys.modules[__name__] = _moved
