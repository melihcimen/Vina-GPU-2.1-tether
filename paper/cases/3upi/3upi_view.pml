# PyMOL scene for case 3upi — seed-stable RESCUE (tethered->B 0.25 A every seed; untethered 0% recover-B)
# Run:  pymol 3upi_view.pml    (from inside paper/cases/3upi/)
# Colors: A=yellow (start mode), B=green (target/alternative mode),
#         tethered=cyan, untethered=salmon.
reinitialize
bg_color white
set ray_shadows, 0
set cartoon_transparency, 0.35

load 3upi_receptor.pdbqt, receptor
hide everything, receptor
show cartoon, receptor
color grey80, receptor

# crystal reference binding modes (the two altlocs; usually the same molecule)
load 3upi_ligandA.mol2, modeA
load 3upi_ligandB.mol2, modeB
hide everything, modeA or modeB
show sticks, modeA or modeB
color yellow, modeA
color green, modeB

# docked best poses
load 3upi_tethered_best.pdbqt, tethered
load 3upi_untethered_best.pdbqt, untethered
hide everything, tethered or untethered
show sticks, tethered or untethered
color cyan, tethered
color salmon, untethered
set stick_radius, 0.16, tethered or untethered

zoom modeB, 6
orient modeB

set label_size, 16
print "Case 3upi: green=target mode B, yellow=mode A, cyan=tethered dock, salmon=untethered dock"
