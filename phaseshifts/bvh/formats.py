"""
Read and write the fixed columns of Fortran files as Fortran does.

A field is a number of columns, not a word. A field without a decimal point has its last digits behind the point.
"""

import re


def real(text, decimals=0):
    """Return the number in a field with the format Fw.d, Ew.d or Dw.d."""
    text = text.replace(" ", "").replace("\t", "")
    if not text:
        return 0.0
    match = re.match(r"^([-+]?)(\d*)(\.?)(\d*)(?:[EeDdQq]?([-+]\d+)|[EeDdQq](\d+))?$", text)
    if not match or not (match.group(2) or match.group(4)):
        raise ValueError("'%s' is not a number" % text)
    sign, whole, point, rest, power, plain = match.groups()
    exponent = int(power or plain or 0)
    if not point:  # the point is not written
        exponent -= decimals
    return float("%s%s.%sE%i" % (sign, whole or "0", rest or "0", exponent))


def integer(text):
    """Return the number in a field with the format Iw."""
    text = text.replace(" ", "").replace("\t", "")
    if not text:
        return 0
    if not re.match(r"^[-+]?\d+$", text):
        raise ValueError("'%s' is not an integer" % text)
    return int(text)


def fields(line, *formats):
    """Return the values in a line. The formats are like "I4", "F8.4", "E14.5" or "X4" for columns which are skipped."""
    values, start = [], 0
    for form in formats:
        width, _, decimals = form[1:].partition(".")
        text = line[start : start + int(width)]
        start += int(width)
        if form[0] == "I":
            values.append(integer(text))
        elif form[0] in "FED":
            values.append(real(text, int(decimals)))
        elif form[0] == "A":
            values.append(text)
    return values


class Reader:
    """The lines of a file one after the other. An error says which line of which file is wrong."""

    def __init__(self, text, name):
        self.lines, self.name, self.number = text.replace("\r\n", "\n").split("\n"), name, 0
        while self.lines and not self.lines[-1].strip():
            self.lines.pop()

    def line(self):
        """Return the next line."""
        if self.number >= len(self.lines):
            raise ValueError("'%s' ends too early, after line %i" % (self.name, self.number))
        self.number += 1
        return self.lines[self.number - 1]

    def end(self):
        """Return True if there is no other line."""
        return self.number >= len(self.lines)

    def finish(self):
        """Raise a ValueError if there is more text, for example a second calculation."""
        if not self.end():
            raise ValueError(
                "line %i of '%s' is behind the last atom type. Each calculation needs its own file"
                % (self.number + 1, self.name)
            )

    def fields(self, *formats):
        """Return the values of the next line in columns with these Fortran formats."""
        line = self.line()
        try:
            return fields(line, *formats)
        except ValueError as error:
            raise ValueError("line %i of '%s': %s" % (self.number, self.name, error)) from error

    def table(self, number, columns, form):
        """Return numbers which fill lines with the given number of columns."""
        values = []
        while len(values) < number:
            values += self.fields(*[form] * min(columns, number - len(values)))
        return values


def column(value, width, decimals):
    """Return the text of a number with a point and as many digits as the width allows, at least the decimals."""
    for digits in range(max(decimals, width), decimals - 1, -1):
        text = "%.*f" % (digits, value)
        if len(text) <= width:
            return text.rjust(width)
    raise ValueError("%g does not fit into %i columns" % (value, width))
