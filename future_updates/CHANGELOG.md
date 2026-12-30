# Post-submission changelog

This changelog provides a chronological record of the developments introduced after the official project submission deadline (23 December 2026 at 11:00 pm CET). Each entry identifies the corresponding folder, the contributor(s) involved and a brief description of the work carried out.

The original submitted deliverables remain unchanged and are therefore not included in this log.

## Update log

| Date | Folder | Author(s) | Summary of changes |
| --- | --- | --- | --- |
| 28/12/2026 | `webapp_development/` | [@saveriomior](https://github.com/saveriomior) | Ported the MATLAB `DynamicApp` to Python as an interactive [Streamlit web application](https://dynamicapp-aeroelasticity-pylaunchable.streamlit.app/) and an offline desktop app, maintaining solver parity with adaptive light/dark SVG plots, closed-form LaTeX matrices, and PDF/ZIP exports. |
| 28/12/2026 | `convergence/` | [@yaaaz1](https://github.com/yaaaz1) | Added an extended aeroelastic convergence study, including a MATLAB script and two CSV files, to assess the influence of additional bending and torsional coordinates on predicted divergence and flutter speeds. |
| 30/12/2026 | `webapp_development/` | [@saveriomior](https://github.com/saveriomior) | Refined the [Streamlit web application](https://dynamicapp-aeroelasticity-pylaunchable.streamlit.app/) by adding a *Basics: Flutter & Divergence* tab 0 (with animated flutter and divergence GIFs, Collar's triangle, and sweep kinematics diagrams), expandable course-based interpretation guides above every analysis tab, and automatic dependency installation in the local Windows launcher (`debug_local_startapp.bat`). |
