"""The browser calculator of the versions before 1.0. It is not a part of this package since version 1.0."""

from phaseshifts._compat import not_offered

get_dist_dir = not_offered(
    "phaseshifts.wasm.get_dist_dir",
    "The browser calculator is not a part of this package. Use the command phsh, without a compiler since version 2.0.",
)
