"""Before 1.0 this script checked the compiled wheels. Version 1 is pure Python, so there is nothing to check here."""

from phaseshifts.lib._old_names import not_offered

__getattr__ = not_offered(
    "phaseshifts.tools.post_cibuildwheel_check",
    "The wheels have no compiled library any more. The script tools/check_archives.py in the repository checks what is "
    "in them.",
)

if __name__ == "__main__":
    __getattr__("main")  # an error, so that no old workflow takes this as a check which passed
