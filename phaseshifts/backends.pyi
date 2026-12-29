from typing import Any

EEASISSS_VIPERLEED_REQUIRED: str
TWO_WAYS: str

class BackendError(Exception):
    status: int

class PhaseShiftBackend:
    name: str | None
    def __init__(self, **kwargs: Any) -> None: ...
    def autogen_from_input(self, bulk_file: Any, slab_file: Any, tmp_dir: Any = ..., **kwargs: Any) -> Any: ...

class BVHBackend(PhaseShiftBackend): ...
class CoreBackend(PhaseShiftBackend): ...

class EEASiSSSBackend(PhaseShiftBackend):
    mode: str
    def __init__(self, mode: str = ..., **kwargs: Any) -> None: ...

DEFAULT_NAME: str
DEFAULT_BACKENDS: dict[str, type[PhaseShiftBackend]]
ALIASES: dict[str, Any]

def register_backend(
    name: str,
    backend_cls: type[PhaseShiftBackend],
    registry: dict[str, type[PhaseShiftBackend]] | None = ...,
) -> None: ...
def get_backend(
    name: str | None,
    registry: dict[str, type[PhaseShiftBackend]] | None = ...,
    aliases: dict[str, Any] | None = ...,
) -> PhaseShiftBackend: ...
