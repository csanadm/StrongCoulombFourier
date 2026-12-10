from pybind11.setup_helpers import Pybind11Extension, build_ext
from setuptools import setup

ext = Pybind11Extension(
    "strongcoulomb",
    ["python/bindings.cpp", "src/fsi_calc.cpp"],
    include_dirs=["include"],
    cxx_std=17,
    extra_compile_args=["-O3"],
)
setup(name="strongcoulomb", ext_modules=[ext], cmdclass={"build_ext": build_ext}, install_requires=["numpy"])
