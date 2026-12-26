"""Run with ParaView's pvpython. Export existing Fortran frames, without resampling."""
import argparse
from pathlib import Path
import xml.etree.ElementTree as ET

import numpy as np
from vtkmodules.util.numpy_support import numpy_to_vtk, numpy_to_vtkIdTypeArray
from vtkmodules.util.vtkConstants import VTK_VERTEX
from vtkmodules.vtkCommonCore import vtkPoints
from vtkmodules.vtkCommonDataModel import vtkCellArray, vtkImageData, vtkUnstructuredGrid
from vtkmodules.vtkIOXML import vtkXMLImageDataWriter, vtkXMLUnstructuredGridWriter

METHODS = ("Bilinear", "CurlFlow")


def array(values, name):
    result = numpy_to_vtk(np.ascontiguousarray(values), deep=True)
    result.SetName(name)
    return result


def particles(xy, local_counts):
    n = len(xy)
    points = vtkPoints()
    points.SetData(array(np.column_stack((xy, np.zeros(n))), "Points"))
    verts = vtkCellArray()
    verts.SetData(numpy_to_vtkIdTypeArray(np.arange(n+1, dtype=np.int64), deep=True),
                  numpy_to_vtkIdTypeArray(np.arange(n, dtype=np.int64), deep=True))
    mesh = vtkUnstructuredGrid()
    mesh.SetPoints(points)
    mesh.SetCells(VTK_VERTEX, verts)
    mesh.GetPointData().AddArray(array(np.arange(1, n+1, dtype=np.int32), "ParticleId"))
    mesh.GetPointData().AddArray(array(local_counts, "SubcellCount"))
    return mesh


def write_frame(mesh, path):
    writer = vtkXMLImageDataWriter() if path.suffix == ".vti" else vtkXMLUnstructuredGridWriter()
    writer.SetFileName(str(path))
    writer.SetInputData(mesh)
    writer.SetDataModeToAppended()
    writer.EncodeAppendedDataOff()
    writer.SetCompressorTypeToZLib()
    if not writer.Write() or writer.GetErrorCode():
        raise OSError(f"VTK write failed: {path}")


def export(folder):
    rows = np.atleast_1d(np.genfromtxt(folder/"frames.csv", delimiter=",", names=True))
    rows = rows[rows["saved"] == 1]
    if not len(rows) or not np.all(np.diff(rows["time"]) > 0):
        raise ValueError("Expected saved frames with increasing times")
    count, bins = int(rows["particles"][0]), 3*int(rows["n"][0])
    if count <= 0 or bins <= 0 or not np.all(rows["particles"] == count) or not np.all(3*rows["n"] == bins):
        raise ValueError("Inconsistent run dimensions")
    # Native Fortran real64 stream: (coordinate, particle, group, saved frame).
    raw = np.memmap(folder/"positions.bin", dtype="=f8", mode="r")
    clouds = raw.reshape(len(rows), 2, count, 2)
    root = folder/"paraview"
    (root/"data").mkdir(parents=True, exist_ok=True)
    series = {key: ET.Element("Collection") for key in (*METHODS, "Density")}
    for row, pair in zip(rows, clouds):
        if not np.all((pair >= 0) & (pair <= 1)):
            raise ValueError("Invalid or out-of-domain particle")
        frame = int(row["frame"])
        density = vtkImageData()
        density.SetDimensions(bins+1, bins+1, 1)
        density.SetSpacing(1/bins, 1/bins, 1.)
        for name, prefix, xy in zip(METHODS, ("bilinear", "curl"), pair):
            # VTK image cells run in x first, then y, starting at the lower left.
            ix, iy = np.minimum((xy*bins).astype(int), bins-1).T
            index = ix + bins*iy
            counts = np.bincount(index, minlength=bins**2).astype(np.int32)
            if (np.count_nonzero(counts == 0) != row[prefix+"_empty"]
                    or counts.max() != row[prefix+"_max"]
                    or not np.isclose(counts.std()/counts.mean(), row[prefix+"_cv"], atol=1e-10, rtol=0)):
                raise ValueError(f"{name} frame {frame}: inconsistent Fortran counts")
            density.GetCellData().AddArray(array(counts, name+"Count"))
            write_frame(particles(xy, counts[index]), root/f"data/{name}_{frame:04d}.vtu")
        density.GetCellData().SetActiveScalars("BilinearCount")
        write_frame(density, root/f"data/Density_{frame:04d}.vti")
        for name, collection in series.items():
            ext = "vti" if name == "Density" else "vtu"
            ET.SubElement(collection, "DataSet", timestep=format(row["time"], ".17g"), part="0",
                          file=f"data/{name}_{frame:04d}.{ext}")
    for name, collection in series.items():
        doc = ET.Element("VTKFile", type="Collection", version="0.1", byte_order="LittleEndian")
        doc.append(collection)
        ET.indent(doc)
        ET.ElementTree(doc).write(root/(name+".pvd"), encoding="utf-8", xml_declaration=True)
    print(f"Wrote {len(rows)} times, {count} points per group and {bins} x {bins} counts to {root}", flush=True)
    return root


def save_view(folder):
    """Use two views rather than translating the physical coordinates."""
    from paraview import simple as pv

    layout = pv.CreateLayout(name="Particle comparison")
    layout.SplitHorizontal(0, 0.5)
    layout.SetSize(1400, 720)
    colors = [(0.0, 0.61, 0.77), (0.91, 0.16, 0.47)]
    for i, name in enumerate(METHODS):
        source = pv.PVDReader(registrationName=name, FileName=str(folder/(name+".pvd")))
        view = pv.CreateView("RenderView")
        layout.AssignView(i+1, view)
        view.UseColorPaletteForBackground = 0
        view.Background = [1, 1, 1]
        view.OrientationAxesVisibility = 0
        view.InteractionMode = "2D"
        display = pv.Show(source, view)
        display.ColorArrayName = ["POINTS", ""]
        display.Representation = "Points"
        display.PointSize = 2.5
        display.AmbientColor = display.DiffuseColor = colors[i]
        title = pv.Text(registrationName=name+" label", Text=("Bilinear", "Curl-Flow")[i])
        label = pv.Show(title, view)
        label.WindowLocation = "Upper Center"
        label.Color = colors[i]
        label.FontSize = 16
        view.CameraParallelProjection = 1
        view.CameraFocalPoint = [0.5, 0.53, 0]
        view.CameraPosition = [0.5, 0.53, 3]
        view.CameraParallelScale = 0.59
    pv.PVDReader(registrationName="Density", FileName=str(folder/"Density.pvd"))
    scene = pv.GetAnimationScene()
    scene.UpdateAnimationUsingDataTimeSteps()
    scene.GoToFirst()
    pv.SaveState(str(folder/"figure17.pvsm"))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("folder", type=Path, help="Fortran folder containing frames.csv and positions.bin")
    parser.add_argument("--data-only", action="store_true", help="skip the ParaView session file")
    args = parser.parse_args()
    output = export(args.folder.resolve())
    if not args.data_only:
        save_view(output)
