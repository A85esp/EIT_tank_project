NEONATAL EIT TANK - PROJECT FOLDER
Alonso, FH Technikum Wien, 28 December 2026

Start with 00_Neonatal_EIT_tank_report.docx. It explains all the work and says which
document, data file and script each result comes from.

FOLDERS
  00_Neonatal_EIT_tank_report.docx   The complete report
  01_source_documents   Earlier documents, D1 to D5. They were corrected on 28 December 2026:
  02_scripts            Python scripts that calculate all the results
  03_data               D6: skin contours traced in 3D Slicer (folder curves)
                        D7: weight and image limits of the two infant scans
  04_results            Tables (CSV), all the numbers (all_results.json) and figures



  fusion_build_tank.py runs inside Autodesk Fusion (Utilities > Add-Ins > Scripts and Add-Ins),
  in an empty design. This English version has not been run in Fusion yet.

NOT INCLUDED
  - D8, the CT of the 2.8 kg newborn (patient images, provided by V. Vodenicharov).
  - D9, meeting minutes and e-mail.
  - The ICRP 143 phantom: download the electronic supplement of the publication,
    https://doi.org/10.1177/0146645320915031
  - The two infant scans: TCIA collection Pediatric-CT-SEG,
    https://doi.org/10.7937/TCIA.X0H0-1706

AXES AND UNITS
  Millimetres. Origin at the centre of the section, +y = sternum, +x = right side of the baby,
  seen from above. Files that end in _cm are in centimetres, for Fusion.

MAIN RESULT FILES
  tank_radius_310mm.csv       Radius of the tank for every degree (Fourier and convex shape)
  tank_outline_mm.csv         360 points of the outline
  electrodes_32.csv           Position of the electrodes and direction of the holes
  lung_right_tank_mm.csv, lung_left_tank_mm.csv   Lung sections, scaled to the tank
  lung_area_by_height.csv     Section of each lung on every CT slice
  shape_slices.csv, lung_area_belt.csv, thorax_comparison.csv   Tables of the report
