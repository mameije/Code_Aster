# COQUE_3D visualization filter for ParaView

The optional `pv_clean_coque3d_filter.py` plugin registers a
**Clean COQUE_3D for visualization** filter in the Mechanics menu.
It is a ParaView/VTK postprocessing utility, not a solver or a change to
the finite-element discretization.

The filter merges composite datasets when required, converts seven-node
two-dimensional cells to six-node quadratic triangles and nine-node
two-dimensional cells to eight-node quadratic quadrilaterals by retaining
their perimeter connectivity, forwards other cells, and preserves the
merged point, cell and field data. It assumes the incoming cell ordering
is compatible with the conversion.

In a compatible ParaView build with Python support and a MED reader,
load the Python plugin via Tools > Manage Plugins > Load New.
Open the MED result, select its dataset, apply the filter and inspect
the resulting fields. Menu labels and plugin compatibility can vary by
version; no particular ParaView release has been newly tested here.

The converted topology is for visualization only. Do not use it as a
replacement for the original solver mesh or as independent numerical
verification of the solution.
