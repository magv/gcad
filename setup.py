from setuptools import setup
from setuptools.command.build_ext import build_ext
import importlib.metadata
import os
import subprocess
import sys

class my_build_ext(build_ext):
    def run(self):
        subprocess.check_call(["make", "build-deps"])
        super().run()

    def build_extensions(self):
        if sys.platform == "darwin":
            extra_link_args = ["-Wl,-dead_strip"]
        else:
            extra_link_args = ["-Wl,--gc-sections"]
        pielog_dir = str(importlib.metadata.distribution("pielog").locate_file("pielog"))
        for ext in self.extensions:
            ext.include_dirs += [os.path.dirname(pielog_dir), pielog_dir]
            ext.extra_link_args.extend(extra_link_args)
        super().build_extensions()

setup(cmdclass={"build_ext": my_build_ext})
