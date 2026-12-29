"""Builds and runs examples/c with the package."""
import sys

from conan import ConanFile
from conan.tools.build import can_run
from conan.tools.cmake import CMake, cmake_layout


class TestPackage(ConanFile):
    settings = "os", "arch", "compiler", "build_type"
    generators = "CMakeDeps", "CMakeToolchain"

    def requirements(self):
        self.requires(self.tested_reference_str)

    def layout(self):
        cmake_layout(self)

    def build(self):
        cmake = CMake(self)
        cmake.configure(build_script_folder="../examples/c")
        cmake.build()

    def test(self):
        if can_run(self):
            CMake(self).ctest(["--output-on-failure"], env="conanrun")
            package = self.dependencies["phaseshifts"]
            if not package.options.shared:
                names = " ".join(package.cpp_info.system_libs)
                self.run(f'"{sys.executable}" ../packaging/system_libraries.py --names {names}', cwd=self.recipe_folder)
