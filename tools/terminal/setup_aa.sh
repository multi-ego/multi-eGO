#!/bin/bash
# All-atom CHARMM36m set-up of one terminal reference peptide (nt_X / ct_X): build, pdb2gmx, dodecahedron 1.2 nm,
# TIP3P, 0.15 M NaCl (neutral), em.tpr.   usage: bash setup_aa.sh <name>    env: GMX, PY
set -euo pipefail
NAME=$1
HERE=$(cd "$(dirname "$0")" && pwd)
ROOT=$(cd "${WORK:-$PWD}" && pwd)   # work dir: aa/, mg/ are created here
GMX=${GMX:-gmx_mpi}; PY=${PY:-python}
export GMXLIB=$ROOT/aa
D=$ROOT/aa/runs/$NAME; mkdir -p "$D"; cd "$D"
$PY "$HERE/build.py" "$NAME" pep.pdb charmm
# termini: nt = first residue-specific start (NH3+/GLY-NH3+/PRO-NH2+) + None on NME; ct = None on ACE + COO-
# Met has residue-specific MET1/MET2 entries listed first
if [[ $NAME == nt_* ]]; then TER="0\n7\n"; else TER="8\n0\n"; fi
[[ $NAME == nt_M ]] && TER="1\n7\n"
[[ $NAME == ct_M ]] && TER="8\n1\n"
printf "$TER" | $GMX pdb2gmx -f pep.pdb -ff charmm36-jul2022 -water tip3p -o conf.gro -p topol.top -i posre.itp -ter >pdb2gmx.log 2>&1
$GMX editconf -f conf.gro -o box.gro -bt dodecahedron -d 1.2 -c >editconf.log 2>&1
$GMX solvate -cp box.gro -cs spc216.gro -p topol.top -o solv.gro >solvate.log 2>&1
$GMX grompp -f ../../mdp/ions.mdp -c solv.gro -p topol.top -o ions.tpr -maxwarn 1 >grompp_ions.log 2>&1
echo SOL | $GMX genion -s ions.tpr -o start.gro -p topol.top -pname SOD -nname CLA -neutral -conc 0.15 >genion.log 2>&1
sed -i.bak "s|$GMXLIB/charmm36-jul2022.ff/|../../charmm36-jul2022.ff/|" topol.top && rm -f topol.top.bak
$GMX grompp -f ../../mdp/em.mdp -c start.gro -p topol.top -o em.tpr >grompp_em.log 2>&1
rm -f ions.tpr mdout.mdp \#*
echo "$NAME: $(grep -c . start.gro) lines, charge $(grep 'Total charge' pdb2gmx.log | tail -1 | awk '{print $3}')"
