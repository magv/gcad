#!/bin/bash


sed -i '' -e 's/from pySecDec import make_package/from .return_arguments import */g' *.py
for f in *.py; do sed -i '' -e "s/make_package/${f%.py} = return_arguments/g" ${f}; done

