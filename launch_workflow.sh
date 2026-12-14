#!/bin/bash

eval 'root -e ".x fm_calibrator.cpp+" -e ".x fm_distributions.cpp+" -e ".x fm_parametrizer.cpp+" -e ".x fm_ana.cpp+" -e ".x fm_Offline.cpp+" -e ".x fm_maker.cpp+" -e ".q" '
python fm_LightGBM.py
# python fm_optimization.py
# python fm_test.py
python fm_match_quality.py
