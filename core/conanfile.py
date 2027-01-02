"""Recipe for Conan 2:   conan create .
Needs cargo and cargo-c 0.10 in the path, Conan does not install them. See docs/use_from_c.md."""
import os
import re
import sys

from conan import ConanFile
from conan.errors import ConanInvalidConfiguration
from conan.tools.apple import fix_apple_shared_install_name
from conan.tools.build import cross_building
from conan.tools.files import copy, load, replace_in_file
from conan.tools.microsoft import is_msvc, is_msvc_static_runtime


class Phaseshifts(ConanFile):
    name = "phaseshifts"
    description = "Free atoms, potentials of crystals and surfaces, and phase shifts for low-energy electron diffraction"
    license = "MIT"
    url = homepage = "https://github.com/Liam-Deacon/phaseshifts"
    package_type = "library"
    settings = "os", "arch", "compiler", "build_type"
    options = {"shared": [True, False]}
    default_options = {"shared": False}
    exports_sources = ("Cargo.toml", "Cargo.lock", "LICENSE", "src/*", "include/*", "packaging/*", "python/Cargo.toml",
                       "python/src/*", "job/Cargo.toml", "job/src/*", "job-c/Cargo.toml", "job-c/src/*",
                       "cli/Cargo.toml", "cli/src/*")
    # cargo wants to see all members of the workspace, but builds only the library
    no_copy_source = True

    def set_version(self):
        manifest = load(self, os.path.join(self.recipe_folder, "Cargo.toml"))
        self.version = re.search(r'^version = "(.+)"', manifest, re.M).group(1)

    def configure(self):  # the interface is C
        self.settings.rm_safe("compiler.libcxx")
        self.settings.rm_safe("compiler.cppstd")

    def _target(self):
        arch = {"x86_64": "x86_64", "armv8": "aarch64"}.get(str(self.settings.arch))
        system = {"Linux": "unknown-linux-gnu", "Macos": "apple-darwin", "Windows": "pc-windows-msvc"}.get(
            str(self.settings.os))
        return f"{arch}-{system}" if arch and system else None

    def validate(self):
        if cross_building(self) and not self._target():
            raise ConanInvalidConfiguration("cross-building only for x86_64 and armv8 with Linux, macOS and Windows")

    def _cargo(self, command):
        kind = "cdylib" if self.options.shared else "staticlib"
        target = f" --target={self._target()}" if cross_building(self) else ""
        flags = "RUSTFLAGS=-Ctarget-feature=+crt-static" if is_msvc(self) and is_msvc_static_runtime(self) else None
        self.run(f'{f"set {flags}&& " if flags else ""}cargo {command} --release --locked --library-type={kind}{target}'
                 f' --prefix=/ --libdir=/lib --destdir="{self.package_folder}" --target-dir="{self.build_folder}"',
                 cwd=self.source_folder)

    def build(self):
        self._cargo("cbuild")

    def package(self):
        self._cargo("cinstall")
        replace_in_file(self, os.path.join(self.package_folder, "lib", "pkgconfig", "phaseshifts.pc"), "prefix=/\n",
                        "prefix=${pcfiledir}/../..\n")
        fix_apple_shared_install_name(self)
        licenses = os.path.join(self.package_folder, "licenses")
        self.run(f'"{sys.executable}" packaging/licenses.py "{licenses}"', cwd=self.source_folder)
        copy(self, "LICENSE", self.source_folder, licenses)

    def package_info(self):
        shared = self.options.shared
        self.cpp_info.libs = ["phaseshifts.dll" if shared and self.settings.os == "Windows" else "phaseshifts"]
        if not shared:  # the libraries of the system which the standard library of Rust needs
            text = load(self, os.path.join(self.package_folder, "lib", "pkgconfig", "phaseshifts.pc"))
            line = re.search("^Libs.private:.*", text, re.M).group()
            self.cpp_info.system_libs = [x for x in re.findall(r" -l(\S+)", line)
                                         if x not in ("c", "System", "msvcrt")]  # the compiler takes these itself
        self.cpp_info.set_property("cmake_file_name", "phaseshifts")
        self.cpp_info.set_property("cmake_target_name", "phaseshifts::phaseshifts")
        self.cpp_info.set_property("pkg_config_name", "phaseshifts")
