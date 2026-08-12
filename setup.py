import sys

from setuptools import setup
from pybind11.setup_helpers import Pybind11Extension, build_ext


if sys.platform.startswith("linux"):
    compile_args = ["-fopenmp"]
    link_args = ["-fopenmp"]
elif sys.platform == "win32":
    compile_args = ["/openmp"]
    link_args = []
else:
    raise RuntimeError(
        "The Python build currently supports Linux and Windows. "
        "OpenMP configuration for this platform has not been defined."
    )


extension = Pybind11Extension(
    "eikonal_solver._core",
    [
        "python/eikonal_solver/_core.cpp",
        "src/eikonalField.cpp",
        "src/grid2D.cpp",
        "src/rayProject.cpp",
    ],
    include_dirs=["src"],
    cxx_std=17,
    extra_compile_args=compile_args,
    extra_link_args=link_args,
)

setup(
    ext_modules=[extension],
    cmdclass={"build_ext": build_ext},
)
