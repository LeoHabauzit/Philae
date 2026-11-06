import os
from pathlib import Path

import fedoo as fd
import numpy as np

# from fedoo.core.boundary_conditions import ListBC, BoundaryCondition
# import Pat
from simuEF.tools_fea import *
from tools_identification import *

cell = "Cuboctahedron40"

typesim = "biaxial_compression"
process_element_repartition(typesim, cell)
