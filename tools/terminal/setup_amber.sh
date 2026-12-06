#!/bin/bash
# Amber ff19SB + OPC set-up of one terminal peptide (the fit target since 6 Dec 2026).
# usage: bash setup_amber.sh <name>   env: GMX, PY.  Uses the force field shipped with GROMACS (no GMXLIB).
set -euo pipefail
NAME=$1; HERE=$(cd "$(dirname "$0")" && pwd)
ROOT=$(cd "${WORK:-$PWD}" && pwd)   # work dir: amber/ is created here
GMX=${GMX:-gmx_mpi}; PY=${PY:-python}; unset GMXLIB
D=$ROOT/amber/runs/$NAME; mkdir -p "$D"; cd "$D"
$PY "$HERE/build.py" "$NAME" pep.pdb amber
printf "0\n0\n" | $GMX pdb2gmx -f pep.pdb -ff amber19sb -water opc -o conf.gro -p topol.top -i posre.itp -ter >pdb2gmx.log 2>&1
$GMX editconf -f conf.gro -o box.gro -bt dodecahedron -d 1.2 -c >editconf.log 2>&1
$GMX solvate -cp box.gro -cs tip4p.gro -p topol.top -o solv.gro >solvate.log 2>&1
$GMX grompp -f ../../mdp/ions.mdp -c solv.gro -p topol.top -o ions.tpr -maxwarn 1 >grompp_ions.log 2>&1
echo SOL | $GMX genion -s ions.tpr -o start.gro -p topol.top -pname NA -nname CL -neutral -conc 0.15 >genion.log 2>&1
$GMX grompp -f ../../mdp/em.mdp -c start.gro -p topol.top -o em.tpr >grompp_em.log 2>&1
rm -f ions.tpr mdout.mdp \#*
echo "$NAME: $(grep -c . start.gro) lines, charge $(grep 'Total charge' pdb2gmx.log | tail -1 | awk '{print $3}')"
