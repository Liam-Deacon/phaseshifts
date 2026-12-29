import pytest

from phaseshifts.backends import (
    BackendError,
    CoreBackend,
    EEASiSSSBackend,
    get_backend,
)


def test_get_backend_default():
    backend = get_backend(None)
    assert isinstance(backend, CoreBackend)


def test_get_backend_unknown():
    with pytest.raises(BackendError):
        get_backend("unknown-backend")


def test_get_backend_eeasisss_constructs():
    backend = get_backend("eeasisss")
    assert isinstance(backend, EEASiSSSBackend)
