import os, shutil
if shutil.which("g++"):
    os.environ.setdefault("CXX","g++")
    os.environ.setdefault("CC","gcc")
from setuptools import setup, Extension
setup(ext_modules=[Extension("jointc84._direct",["a82/src/direct.cpp"],
    language="c++",extra_compile_args=["-O3","-std=c++17","-UNDEBUG"])])
