"""The browser calculator of the versions before 1.0. It is not a part of version 1.0 and returns with version 2.0."""

from phaseshifts._compat import not_offered

get_dist_dir = not_offered(
    "phaseshifts.wasm.get_dist_dir", "The browser calculator returns with version 2.0. Use the command phsh until then."
)
