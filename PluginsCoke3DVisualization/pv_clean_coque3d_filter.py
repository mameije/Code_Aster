from vtkmodules.util.vtkAlgorithm import VTKPythonAlgorithmBase

from vtkmodules.vtkCommonDataModel import (
    vtkUnstructuredGrid,
)

from vtkmodules.vtkCommonCore import vtkIdList

from vtkmodules.util.vtkConstants import (
    VTK_QUADRATIC_TRIANGLE,
    VTK_QUADRATIC_QUAD,
)

from paraview.util.vtkAlgorithm import (
    smproxy,
    smproperty,
    smdomain,
    smhint,
)


## Depends on paraview version 
try:
    from vtkmodules.vtkFiltersParallel import vtkMergeBlocks
except ImportError:
    from paraview.modules.vtkPVVTKExtensionsMisc import vtkMergeBlocks


@smproxy.filter(
    name="CleanCoque3D",
    label="Clean COQUE_3D for visualization",
)
@smhint.xml(
    '<ShowInMenu category="Mechanics"/>'
)
@smproperty.input(name="Input")
@smdomain.datatype(
    dataTypes=[
        "vtkMultiBlockDataSet",
        "vtkPartitionedDataSetCollection",
        "vtkUnstructuredGrid",
    ],
    composite_data_supported=True,
)
class CleanCoque3D(VTKPythonAlgorithmBase):

    def __init__(self):

        super().__init__(
            nInputPorts=1,
            nOutputPorts=1,
            inputType="vtkDataObject",
            outputType="vtkUnstructuredGrid",
        )

        # IMPORTANT:
        # Keep VTK objects alive for the whole lifetime of the filter.
        # prevent the Python garbage collector 
        self._merge = vtkMergeBlocks()
        self._merge.SetMergePoints(True)

        # Persistent intermediate objects
        self._merged = vtkUnstructuredGrid()
        self._grid = vtkUnstructuredGrid()

    # -------------------------------------------------------------------------
    # RequestData
    # -------------------------------------------------------------------------

    def RequestData(self, request, inInfo, outInfo):
        input_data = self.GetInputData(
            inInfo,
            0,
            0,
        )

        output = vtkUnstructuredGrid.GetData(
            outInfo,
            0,
        )

        if input_data is None:
            return 0

        # =====================================================================
        # 1. Merge composite dataset
        # =====================================================================

        if input_data.IsA("vtkUnstructuredGrid"):

            # No merge necessary
            self._merged.ShallowCopy(
                input_data
            )

        elif input_data.IsA("vtkCompositeDataSet"):

            self._merge.SetInputDataObject(
                input_data
            )

            self._merge.Update()

            merged_output = vtkUnstructuredGrid.SafeDownCast(
                self._merge.GetOutputDataObject(0)
            )

            if merged_output is None:
                raise RuntimeError(
                    "vtkMergeBlocks did not produce "
                    "a vtkUnstructuredGrid"
                )

            # Important:
            # store the result in a persistent VTK object.
            self._merged.ShallowCopy(
                merged_output
            )

        else:

            raise RuntimeError(
                "Expected vtkCompositeDataSet "
                "or vtkUnstructuredGrid, got "
                + input_data.GetClassName()
            )

        merged = self._merged

        # =====================================================================
        # 2. Rebuild topology
        # =====================================================================

        self._grid.Initialize()

        # Keep exactly the same point IDs
        self._grid.SetPoints(
            merged.GetPoints()
        )

        self._grid.Allocate(
            merged.GetNumberOfCells()
        )

        for cell_id in range(
            merged.GetNumberOfCells()
        ):

            cell = merged.GetCell(cell_id)

            if cell is None:
                continue

            ids = cell.GetPointIds()

            npts = cell.GetNumberOfPoints()
            dim = cell.GetCellDimension()

            # TRIA7 -> TRIA6
            if dim == 2 and npts == 7:
                new_ids = vtkIdList()
                new_ids.SetNumberOfIds(6)

                for i in range(6):
                    new_ids.SetId(
                        i,
                        ids.GetId(i)
                    )

                self._grid.InsertNextCell(
                    VTK_QUADRATIC_TRIANGLE,
                    new_ids,
                )

            # QUAD9 -> QUAD8
            elif dim == 2 and npts == 9:
                new_ids = vtkIdList()
                new_ids.SetNumberOfIds(8)

                for i in range(8):
                    new_ids.SetId(
                        i,
                        ids.GetId(i)
                    )

                self._grid.InsertNextCell(
                    VTK_QUADRATIC_QUAD,
                    new_ids,
                )

            # forward other elements
            else:
                self._grid.InsertNextCell(
                    cell.GetCellType(),
                    ids,
                )

        # =====================================================================
        # 3. Preserve fields / MED metadata
        # =====================================================================

        # NOEU fields: DEPL, TEMP, ...
        self._grid.GetPointData().ShallowCopy(
            merged.GetPointData()
        )

        # Includes potential internal arrays used by MED / ELNO
        self._grid.GetCellData().ShallowCopy(
            merged.GetCellData()
        )

        # MED / ELNO / ELGA metadata
        self._grid.GetFieldData().ShallowCopy(
            merged.GetFieldData()
        )

        # =====================================================================
        # 4. Output
        # =====================================================================

        output.ShallowCopy(
            self._grid
        )

        return 1
