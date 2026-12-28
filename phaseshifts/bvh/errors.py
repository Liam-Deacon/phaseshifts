"""The exception for a calculation which has no result."""


class ProgramError(ValueError, RuntimeError):
    """
    A program gives no result for this input. No file of the caller was changed.

    Parameters
    ----------
    text : str
        The message for the user.
    status : int
        The number which the function returned for this error in older versions, or 1.
    log : sequence of str
        The last lines which the program wrote.
    """

    def __init__(self, text, status=1, log=()):
        ValueError.__init__(self, text)
        self.status, self.log = status, list(log)
