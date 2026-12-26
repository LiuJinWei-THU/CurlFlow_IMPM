"""Check the exported state, physical times and all fields using pvpython."""
import argparse
import csv
from pathlib import Path

import numpy as np
from paraview import simple as pv
from vtkmodules.util.numpy_support import vtk_to_numpy


def verify(folder):
    with (folder/"frames.csv").open() as source:
        rows = [r for r in csv.DictReader(source) if int(r["saved"])]
    times = [float(r["time"]) for r in rows]
    npoints = int(rows[0]["particles"])
    bins = 3*int(rows[0]["n"])
    clouds = np.memmap(folder/"positions.bin", dtype="=f8", mode="r").reshape(len(rows), 2, npoints, 2)
    pv.LoadState(str(folder/"paraview"/"figure17.pvsm"))
    readers = {Path(obj.FileName).stem: obj for obj in pv.GetSources().values()
               if obj.SMProxy.GetXMLName() == "PVDReader"}
    assert sorted(readers) == ["Bilinear", "CurlFlow", "Density"]
    assert len(pv.GetRenderViews()) == 2
    np.testing.assert_allclose(pv.GetTimeKeeper().TimestepValues, times, atol=1e-13, rtol=0)
    for reader in readers.values():
        np.testing.assert_allclose(reader.TimestepValues, times, atol=1e-13, rtol=0)
    ids = np.arange(1, npoints+1)
    for row, t, frame in zip(rows, times, clouds):
        grids = {}
        for name, reader in readers.items():
            reader.UpdatePipeline(time=t)
            grids[name] = reader.GetClientSideObject().GetOutputDataObject(0)
        image = grids["Density"]
        assert image.GetDimensions() == (bins+1, bins+1, 1)
        for method, prefix, xy in zip(("Bilinear", "CurlFlow"), ("bilinear", "curl"), frame):
            mesh = grids[method]
            assert mesh.GetNumberOfPoints() == mesh.GetNumberOfCells() == npoints
            xyz = vtk_to_numpy(mesh.GetPoints().GetData())
            np.testing.assert_array_equal(xyz[:, :2], xy)
            assert not np.any(xyz[:, 2])
            attrs = mesh.GetPointData()
            np.testing.assert_array_equal(vtk_to_numpy(attrs.GetArray("ParticleId")), ids)
            # Reconstruct density independently using bin-edge searches.
            edges = np.arange(1, bins, dtype=float)
            col, line = np.searchsorted(edges, xy.T*bins, side="right")
            cells = np.zeros((bins, bins), dtype=int)
            np.add.at(cells, (line, col), 1)
            saved = vtk_to_numpy(image.GetCellData().GetArray(method+"Count"))
            np.testing.assert_array_equal(cells.ravel(), saved)
            np.testing.assert_array_equal(cells[line, col], vtk_to_numpy(attrs.GetArray("SubcellCount")))
            assert np.count_nonzero(saved == 0) == int(row[prefix+"_empty"])
            assert saved.max() == int(row[prefix+"_max"])
    print(f"ParaView verified {len(times)} frames, 2 x {npoints} points and {bins} x {bins} cell counts.")
    print(f"Time range {times[0]} to {times[-1]}.")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("folder", type=Path)
    verify(parser.parse_args().folder.resolve())
