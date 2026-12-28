#!/usr/bin/env python
# encoding: utf-8

##############################################################################
# Author: Liam Deacon                                                        #
#                                                                            #
# Contact: liam.deacon@diamond.ac.uk                                         #
#                                                                            #
# Created on 15 Apr 2015                                                     #
#                                                                            #
# Copyright: Copyright (C) 2015 Liam Deacon                                  #
#                                                                            #
# License: MIT License                                                       #
#                                                                            #
# Permission is hereby granted, free of charge, to any person obtaining a    #
# copy of this software and associated documentation files (the "Software"), #
# to deal in the Software without restriction, including without limitation  #
# the rights to use, copy, modify, merge, publish, distribute, sublicense,   #
# and/or sell copies of the Software, and to permit persons to whom the      #
# Software is furnished to do so, subject to the following conditions:       #
#                                                                            #
# The above copyright notice and this permission notice shall be included in #
# all copies or substantial portions of the Software.                        #
#                                                                            #
# THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND, EXPRESS OR #
# IMPLIED, INCLUDING BUT NOT LIMITED TO THE WARRANTIES OF MERCHANTABILITY,   #
# FITNESS FOR A PARTICULAR PURPOSE AND NONINFRINGEMENT. IN NO EVENT SHALL    #
# THE AUTHORS OR COPYRIGHT HOLDERS BE LIABLE FOR ANY CLAIM, DAMAGES OR OTHER #
# LIABILITY, WHETHER IN AN ACTION OF CONTRACT, TORT OR OTHERWISE, ARISING    #
# FROM, OUT OF OR IN CONNECTION WITH THE SOFTWARE OR THE USE OR OTHER        #
# DEALINGS IN THE SOFTWARE.                                                  #
#                                                                            #
##############################################################################
"""Utility helpers for filesystem paths and file copying."""
from __future__ import print_function, unicode_literals
from __future__ import absolute_import, division, with_statement

import contextlib
import errno
import functools
import stat
import sys
import time
import os
import tempfile
import uuid
from glob import glob
from shutil import copy, copy2, copymode, rmtree


def expand_filepath(path):
    """Expands the filepath for environment and user variables"""
    return os.path.normpath(os.path.expanduser(os.path.expandvars(path)))


def find_file(path):
    """Return the name of an existing file or folder. The path can have variables and wildcards, as in a shell."""
    name = os.path.expanduser(os.path.expandvars(path))
    names = [name] if os.path.exists(name) else sorted(glob(name))
    if not names:
        raise IOError("filename '%s' not found" % path)
    return names[0]


def _identity(name):
    """Return a value which is the same for all names of one file."""
    if os.path.exists(name):
        status = os.stat(name)
        return status.st_dev, status.st_ino
    name = os.path.normcase(os.path.realpath(name))
    return name.lower() if sys.platform == "darwin" else name  # small and large letters are the same there


def same_file(first, second):
    """Return True if two names belong to the same file. The files do not need to exist."""
    return _identity(first) == _identity(second)


def check_different(filenames, copies=False):
    """
    Raise a ValueError if two results would be in one file, also because of a link.

    With `copies` the same name in two folders is no error, because one of them is a copy of the other one.
    """
    known = {}
    for name in filenames:
        if name == os.devnull or (os.path.exists(name) and not os.path.isfile(name)):  # for example /dev/stdout
            continue
        identity = _identity(name)
        if identity in known and not (copies and os.path.basename(known[identity]) == os.path.basename(name)):
            raise ValueError(
                "Two output files, '%s' and '%s', are the same file. No file was written." % (known[identity], name)
            )
        known.setdefault(identity, name)


def check_writable(filename):
    """
    Raise an error, before a calculation, if this file cannot be written. A missing folder is no error.

    A file which is read-only is an error too, because the user wants to keep it. A new file could take its place.
    """
    place = os.path.abspath(filename)
    error = errno.EISDIR if os.path.isdir(place) else 0
    while not os.path.exists(place):
        place = os.path.dirname(place)
        error = 0 if os.path.isdir(place) else errno.ENOTDIR
    if not error and not os.access(place, os.W_OK):
        error = errno.EACCES
    texts = {errno.EISDIR: "The output file is a folder", errno.EACCES: "The output file cannot be written"}
    if error:
        raise OSError(error, texts.get(error) or os.strerror(error), filename)


def replace_files(files):
    """
    Write several files, given as [(filename, write)]. Each function `write` gets the name of a new file.

    The new files take the places of the old ones at the end. So after an error all old files are still there, and
    another process can read the old content or the new one, but never a part of it. Two names of one file are an error.
    """
    check_different([filename for filename, _ in files])
    new_files, old_files, replaced = [], {}, []
    try:
        for filename, write in files:
            check_writable(filename)
            if not os.path.isdir(os.path.dirname(os.path.realpath(filename))):
                raise OSError(errno.ENOENT, os.strerror(errno.ENOENT), filename)
            filename = os.path.realpath(filename)  # a link stays a link
            old = os.path.isfile(filename)
            if os.path.exists(filename) and not (old and os.access(os.path.dirname(filename), os.W_OK)):
                write(filename)  # for example /dev/stdout
                continue
            new = "%s.%s.new" % (filename, uuid.uuid4().hex)
            new_files.append((new, filename))
            write(new)
            if old:
                with contextlib.suppress(OSError):  # not every file system has permissions
                    copymode(filename, new)
        for _, filename in new_files if len(new_files) > 1 else []:
            if os.path.isfile(filename):
                old_files[filename] = "%s.%s.old" % (filename, uuid.uuid4().hex)
                copy2(filename, old_files[filename])
        for new, filename in new_files:
            _replace(new, filename)
            replaced.append(filename)
    except BaseException:
        for filename in replaced:  # one of the next files could not be replaced
            with contextlib.suppress(OSError):
                if filename in old_files:
                    _replace(old_files.pop(filename), filename)
                else:
                    os.remove(filename)
        raise
    finally:
        for name in [new for new, _ in new_files] + list(old_files.values()):
            with contextlib.suppress(OSError):
                os.remove(name)


def _replace(new, filename):
    for wait in [0.1] * 20 if os.name == "nt" else []:  # not possible there while another program reads the file
        try:
            return os.replace(new, filename)
        except PermissionError:
            time.sleep(wait)
    return os.replace(new, filename)


def replace_file(filename, write):
    """Write one file with the function `write`, see :func:`replace_files`."""
    replace_files([(filename, write)])


def write_text(filename, text, **options):
    """Write a text file, see :func:`replace_files`. The options are those of open."""

    def write(name):
        with open(name, "w", **options) as handle:
            handle.write(text)

    replace_file(filename, write)


LOCK_NAME = ".phsh-lock"


class WorkFolder(str):
    """
    The folder for the intermediate files of one run.

    Without a name it is a new folder which only the user can read. It is deleted after the run, but it stays after an
    error, and its name is on the screen. A folder with a name stays with all files. It is locked, so a second run in
    it at the same time is an error. The system gives the lock back if the run ends in any way.
    """

    def __new__(cls, name=None):
        folder = str.__new__(cls, name or tempfile.mkdtemp(prefix="phsh_"))
        folder.lock, folder.private, folder.made = None, not name, None
        if name:
            os.makedirs(folder, exist_ok=True)
            folder._take_lock()
        return folder

    def _take_lock(self):
        """Lock the empty file in this folder, or raise an error before anything is calculated."""
        from phaseshifts.bvh.programs import _open_lock

        path = os.path.join(self, LOCK_NAME)
        for wait in (0.1, 0.1, 0):  # a run which ends at this moment deletes the file
            try:
                with open(os.open(path, os.O_CREAT | os.O_EXCL | os.O_RDWR, 0o600)) as handle:
                    self.made = os.fstat(handle.fileno())
            except FileExistsError as err:  # from a run which is still going, or which was killed
                with contextlib.suppress(FileNotFoundError):
                    status = os.lstat(path)
                    if not stat.S_ISREG(status.st_mode) or status.st_size:
                        raise RuntimeError("'%s' is not from phsh, so it stays. Use another folder" % path) from err
            except PermissionError:
                if os.name != "nt" or not wait:
                    raise
            try:
                self.lock = _open_lock(path, False)
            except PermissionError:
                raise
            except OSError:  # not every file system has locks
                sys.stderr.write("phsh: the folder '%s' has no lock. Do not use it for two runs at once\n" % self)
                self._delete_lock()
                return
            if self.lock:
                return
            self.made = None  # another run has it
            time.sleep(wait)
        raise RuntimeError("The folder '%s' is used by another run of phsh. Use another one" % self)

    def _delete_lock(self):
        """Delete the file which this run has made. Another file with its name stays, and also one with content."""
        path = os.path.join(self, LOCK_NAME)
        with contextlib.suppress(OSError):
            status = os.lstat(path)
            if self.made and os.path.samestat(self.made, status) and not status.st_size:
                os.remove(path)

    def close(self, failed=False):
        """End the work with this folder."""
        if self.lock:
            if os.name == "nt":  # an open file cannot be deleted there
                self.lock.close()
            self._delete_lock()
            self.lock.close()
        elif self.private and failed and os.listdir(self):
            sys.stderr.write("phsh: the intermediate files are in '%s'\n" % self)
        elif self.private:
            rmtree(self, ignore_errors=True)


@contextlib.contextmanager
def work_folder(name=None):
    """Return a folder for one run, see WorkFolder. The command phsh has it already, and closes it itself."""
    if isinstance(name, WorkFolder):
        yield name
        return
    folder, failed = WorkFolder(name), True
    try:
        yield folder
        failed = False
    finally:
        folder.close(failed)


class FileUtils(object):
    """Class for performing phase shift related file operations."""

    @staticmethod
    def expand_filepath(path):
        """Backwards-compatible helper mirroring module-level expand_filepath."""
        return expand_filepath(path)

    @staticmethod
    def copy_files(files, dst, verbose=False):
        """Copy all files into a folder, or none of them. Return the files which could not be copied."""
        # check if using native Windows Python with cygwin
        env = ""
        if str(sys.platform).startswith("win") and dst.startswith("/cygdrive"):
            cleed_phase = os.environ.get("CLEED_PHASE")
            if cleed_phase == dst:
                env = "CLEED_PHASE="
            dst = '"%s"' % (dst.split("/")[2] + ":" + os.path.sep.join(dst.split("/")[3:]))

        # do check and create directory if needed
        if os.path.isfile(dst):
            dst = os.path.dirname(dst)
        if not os.path.isdir(dst):
            try:
                os.makedirs(dst)
            except OSError as err:
                if err.errno != errno.EEXIST:
                    raise

        # copy each phase shift file to directory
        if verbose:
            print("\nCopying files to %s'%s'" % (env, dst))
        failed = []
        targets = [os.path.join(dst, os.path.basename(filename)) for filename in files]
        for filename, target in zip(files, targets):
            try:
                check_writable(target)
                with open(filename, "rb"):
                    pass
            except OSError as error:
                failed.append(filename)
                sys.stderr.write("Cannot copy file '%s': %s\n" % (filename, error))
        if not failed:
            try:
                replace_files([(new, functools.partial(copy, old)) for old, new in zip(files, targets)])
                if verbose:
                    print("\n".join(map(os.path.basename, files)))
            except (OSError, ValueError) as error:  # for example two files with one name
                failed = list(files)
                sys.stderr.write("Cannot copy the files %s: %s\n" % (files, error))
        sys.stderr.flush()
        return failed
