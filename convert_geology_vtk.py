"""Rasterize VTK geological solids into a regular KarstWeave lithology grid.

The command works with closed triangular surfaces or VTK volume meshes.  It
does not silently interpret an open fault/horizon surface as a rock volume.
Coordinates are taken from the VTK file (usually projected metres); the
specified world origin becomes local (0,0,0) in the exported NPZ.
"""
from __future__ import annotations

import argparse
import json
from pathlib import Path

import numpy as np


def read_vtk(path):
    try:
        import vtk
    except ImportError as exc:
        raise RuntimeError('VTK conversion requires vtk. Install it with python -m pip install -r requirements-vtk.txt') from exc
    path = Path(path)
    readers = {'.vtk': vtk.vtkGenericDataObjectReader,
               '.vtu': vtk.vtkXMLUnstructuredGridReader,
               '.vti': vtk.vtkXMLImageDataReader,
               '.vtr': vtk.vtkXMLRectilinearGridReader,
               '.vts': vtk.vtkXMLStructuredGridReader,
               '.vtp': vtk.vtkXMLPolyDataReader}
    if path.suffix.lower() not in readers:
        raise ValueError(f'Unsupported file extension {path.suffix}. Use VTK, VTU, VTI, VTR, VTS, or VTP.')
    reader = readers[path.suffix.lower()]()
    reader.SetFileName(str(path))
    reader.Update()
    dataset = reader.GetOutput()
    if dataset is None or dataset.GetNumberOfPoints() == 0:
        raise ValueError(f'The VTK file is empty or could not be read: {path}')
    return dataset


def sample_solid(dataset, points):
    import vtk
    from vtk.util.numpy_support import vtk_to_numpy, numpy_to_vtk

    if dataset.IsA('vtkPolyData'):
        clean = vtk.vtkCleanPolyData()
        clean.SetInputData(dataset)
        clean.Update()
        triangulate = vtk.vtkTriangleFilter()
        triangulate.SetInputData(clean.GetOutput())
        triangulate.Update()
        surface = triangulate.GetOutput()
        select = vtk.vtkSelectEnclosedPoints()
        select.SetSurfaceData(surface)
        select.CheckSurfaceOn()
        if not select.IsSurfaceClosed(surface):
            raise ValueError('The geological surface is open. Supply a closed solid or specify the top '
                             'and base surfaces with --between.')
        pointset = vtk.vtkPolyData()
        vtk_points = vtk.vtkPoints()
        vtk_points.SetData(numpy_to_vtk(np.ascontiguousarray(points), deep=True))
        pointset.SetPoints(vtk_points)
        select.SetInputData(pointset)
        select.Update()
        return vtk_to_numpy(select.GetOutput().GetPointData().GetArray('SelectedPoints')).astype(bool)

    if not dataset.IsA('vtkDataSet'):
        raise ValueError('The input must be a VTK geological solid or surface.')
    if dataset.GetNumberOfCells() == 0 or dataset.GetCell(0).GetCellDimension() < 3:
        raise ValueError('The input is an open geological surface. Specify the top and base surfaces with --between.')
    locator = vtk.vtkStaticCellLocator()
    locator.SetDataSet(dataset)
    locator.BuildLocator()
    return np.fromiter((locator.FindCell(point) >= 0 for point in points),
                       dtype=bool, count=len(points))


def surface_heights(surface, xy, zmin, zmax):
    """Intersect vertical lines with a triangulated horizon; ambiguous lines fail."""
    import vtk
    if not surface.IsA('vtkPolyData'):
        filt = vtk.vtkDataSetSurfaceFilter()
        filt.SetInputData(surface)
        filt.Update()
        surface = filt.GetOutput()
    triangles = vtk.vtkTriangleFilter()
    triangles.SetInputData(surface)
    triangles.Update()
    tree = vtk.vtkOBBTree()
    tree.SetDataSet(triangles.GetOutput())
    tree.BuildLocator()
    heights = np.full(len(xy), np.nan)
    ambiguous = 0
    for i, (x, y) in enumerate(xy):
        hits = vtk.vtkPoints()
        ids = vtk.vtkIdList()
        tree.IntersectWithLine([float(x), float(y), float(zmin)],
                               [float(x), float(y), float(zmax)], hits, ids)
        if hits.GetNumberOfPoints() == 1:
            heights[i] = hits.GetPoint(0)[2]
        elif hits.GetNumberOfPoints() > 1:
            ambiguous += 1
    if ambiguous:
        raise ValueError(f'{ambiguous} vertical lines intersect the horizon more than once, indicating folds '
                         'or overlaps. Supply a closed three-dimensional geological solid instead.')
    return heights


def make_grid(extent, cell_size, world_origin):
    extent = np.asarray(extent, float)
    cell_size = np.asarray(cell_size, float)
    world_origin = np.asarray(world_origin, float)
    if extent.shape != (3,) or cell_size.shape != (3,) or world_origin.shape != (3,):
        raise ValueError('Domain dimensions, voxel sizes, and the world-coordinate origin must each have three values.')
    if np.any(extent <= 0) or np.any(cell_size <= 0):
        raise ValueError('Domain dimensions and voxel sizes must be positive.')
    shape = np.rint(extent/cell_size).astype(int)
    if np.any(np.abs(shape*cell_size-extent) > 1e-6):
        raise ValueError('Each domain dimension must be a whole multiple of the corresponding voxel size.')
    axis = [world_origin[j] + (np.arange(shape[j])+.5)*cell_size[j] for j in range(3)]
    world_points = np.stack(np.meshgrid(*axis,indexing='ij'),-1).reshape(-1,3)
    return tuple(shape), world_points


def convert(extent, cell_size, world_origin, solids, between, output,
            default_code=0, topography=None):
    shape, points = make_grid(extent, cell_size, world_origin)
    codes = np.full(len(points), int(default_code), dtype=np.int32)
    provenance = []
    xy, xy_index = np.unique(points[:,:2],axis=0,return_inverse=True)
    zmin=float(points[:,2].min()-1000)
    zmax=float(points[:,2].max()+1000)
    for code, filename in solids:
        mesh = read_vtk(filename)
        mask = sample_solid(mesh, points)
        codes[mask] = int(code)
        provenance.append(dict(kind='solid',code=int(code),file=str(Path(filename).resolve()),
                               selected_voxels=int(mask.sum())))
    for code, top_file, base_file in between:
        top = surface_heights(read_vtk(top_file),xy,zmin,zmax)[xy_index]
        base = surface_heights(read_vtk(base_file),xy,zmin,zmax)[xy_index]
        if np.any(np.isfinite(top) & np.isfinite(base) & (top < base)):
            raise ValueError('The top surface falls below the base in part of the domain. '
                             'Check the file order and the geological model.')
        mask = np.isfinite(top) & np.isfinite(base) & (points[:,2] <= top) & (points[:,2] >= base)
        codes[mask] = int(code)
        provenance.append(dict(kind='between',code=int(code),top=str(Path(top_file).resolve()),
                               base=str(Path(base_file).resolve()),selected_voxels=int(mask.sum())))
    if topography is not None:
        surface=surface_heights(read_vtk(topography),xy,zmin,zmax)[xy_index]
        clipped=np.isfinite(surface) & (points[:,2] <= surface)
        removed=int(np.count_nonzero((codes!=default_code)&~clipped))
        codes[~clipped]=int(default_code)
        provenance.append(dict(kind='topographic_clip',file=str(Path(topography).resolve()),
                               removed_voxels=removed))
    if not provenance:
        raise ValueError('Specify at least one --unit or --between.')
    if not np.any(codes != default_code):
        raise ValueError('No geological solid intersects the selected domain. Check the world coordinates and extent.')
    output = Path(output)
    output.parent.mkdir(parents=True,exist_ok=True)
    np.savez_compressed(output,codes=codes.reshape(shape),origin_m=np.zeros(3),
                        spacing_m=np.asarray(cell_size,float),
                        world_origin_m=np.asarray(world_origin,float))
    metadata=dict(output=str(output.resolve()),shape=list(map(int,shape)),extent_m=list(map(float,extent)),
                  spacing_m=list(map(float,cell_size)),
                  world_origin_m=list(map(float,world_origin)),
                  unit_counts={str(int(k)):int(v) for k,v in zip(*np.unique(codes,return_counts=True))},
                  sources=provenance)
    output.with_suffix('.json').write_text(json.dumps(metadata,ensure_ascii=False,indent=2),encoding='utf-8')
    return metadata


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description='Convert three-dimensional VTK geology to a regular lithology grid')
    parser.add_argument('--extent',nargs=3,type=float,required=True,metavar=('LX','LY','LZ'))
    parser.add_argument('--cell-size',nargs=3,type=float,required=True,metavar=('DX','DY','DZ'))
    parser.add_argument('--world-origin',nargs=3,type=float,required=True,metavar=('X0','Y0','Z0'))
    parser.add_argument('--unit',action='append',nargs=2,metavar=('CODE','VTK_SOLID'),default=[])
    parser.add_argument('--between',action='append',nargs=3,metavar=('CODE','TOP_VTK','BASE_VTK'),default=[])
    parser.add_argument('--default-code',type=int,default=0)
    parser.add_argument('--clip-topography',type=Path)
    parser.add_argument('--output',type=Path,required=True)
    args = parser.parse_args()
    result = convert(args.extent,args.cell_size,args.world_origin,args.unit,args.between,
                     args.output,args.default_code,args.clip_topography)
    print(json.dumps(result,ensure_ascii=False,indent=2))
