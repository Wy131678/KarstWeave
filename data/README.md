# Port del Comte geology data

The Port del Comte example uses `port_cadi_corones_100m.npz`, derived from the *3D aquifer model of the Port del Comte area v1.0 (2024)* by the Institut Cartogràfic i Geològic de Catalunya (ICGC), used under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). The derivation selects the Cadí and Corones horizons, clips the study area to the paper's model domain, classifies the cells on a 100 m voxel grid, and applies the topographic mask.

The original VTK inputs in `Port_del_Comte_source/` are from the same ICGC model and are also under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). Their names have been shortened, and their decoded VTK contents match the originals. The topographic surface is stored as `topography.vtk.gz`. The [source manifest](Port_del_Comte_source/manifest.json) lists the upstream archive members and SHA-256 checksums, including checksums for the compressed and decoded topography. The voxel conversion uses three lithologic surfaces and one topographic surface. The five spring point files provide geographic context for the case figures.

[ICGC model information](https://www.icgc.cat/en/Tools-and-viewers/Viewers/Geoindex-viewers/Geoindex-3D-Viewer-geological-resources/3D-model-aquifers-Port-del-Comte) · [Dataset metadata](https://catalegs.ide.cat/geonetwork/geonetwork/api/records/model-3d-aquifers-port-comte-v1r0) · [Technical specifications, sections 1.7–1.8](https://datacloud.ide.cat/especificacions/model-3d-aquifers-port-comte-v1r0-esp-01ca-20241210.pdf)

## Grid and coordinate system

- Axes are easting, northing, and elevation. Horizontal coordinates use ETRS89 / UTM zone 31N (EPSG:25831). The source elevations are orthometric heights relative to the mean sea level at Alacant.
- The world origin is `(370000, 4669000, 700)` m. KarstWeave uses local coordinates relative to that point.
- The grid is `40 × 20 × 12` cells at 100 m spacing, covering `4000 × 2000 × 1200` m.
- Code 0 covers 6,424 cells outside the selected units or without usable horizons. Code 1 labels 2,895 Cadí cells and code 2 labels 281 Corones cells.
- The example's inlet and outlet locations and unit coefficients are modeling assumptions. The ICGC spring points locate surface springs, and the generated centerlines represent simulated pathways.

## Rebuild the grid

The supplied grid can be used directly. To regenerate it, run the following from the repository root in a Python environment with NumPy and VTK. The commands unpack the topographic surface and write a separate grid under `runs/rebuilt_port_del_comte/`.

```text
python -c "from pathlib import Path; import gzip; out = Path('runs/rebuilt_port_del_comte/topography.vtk'); out.parent.mkdir(parents=True, exist_ok=True); out.write_bytes(gzip.decompress(Path('data/Port_del_Comte_source/topography.vtk.gz').read_bytes()))"
python convert_geology_vtk.py --extent 4000 2000 1200 --cell-size 100 100 100 --world-origin 370000 4669000 700 --between 1 data/Port_del_Comte_source/contact_cadi_corones.vtk data/Port_del_Comte_source/base_cadi.vtk --between 2 data/Port_del_Comte_source/top_corones.vtk data/Port_del_Comte_source/contact_cadi_corones.vtk --clip-topography runs/rebuilt_port_del_comte/topography.vtk --output runs/rebuilt_port_del_comte/port_cadi_corones_100m.npz
```

The rebuilt grid should contain the same `codes`, `origin_m`, `spacing_m`, and `world_origin_m` arrays as the supplied grid. The supplied file's SHA-256 is `194e2e50c1b7159f4978bf36b7af94a9cac7e0137768c83c6a5f5bf95ff2580a`. Its [metadata](port_cadi_corones_100m.json) records the grid geometry and conversion inputs.
