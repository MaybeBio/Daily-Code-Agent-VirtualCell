"""Run a pytest file under the Slurm python wrappers: python scripts/slurm/tf_pytest.py tests/test_model_x.py"""
import sys

import pytest

sys.exit(pytest.main([*sys.argv[1:], "-q", "-p", "no:cacheprovider"]))
