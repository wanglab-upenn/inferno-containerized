#!/bin/bash

## INFERNO.sh
## Alex Amlie-Wolf
## wrapper script for the main INFERNO python function so that you can run it in bsub

export PATH=$PATH:/opt/inferno/bin/

## just feed all the arguments to the python script
python -u /opt/inferno/code/INFERNO/INFERNO.py $*
