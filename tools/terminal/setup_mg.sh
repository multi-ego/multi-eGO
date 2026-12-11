#!/bin/bash
# MG-prior set-up of one terminal reference peptide (nt_X / ct_X), two topologies:
#   topol_full.top : multi-eGO --egos mg as it is (coil CMAP, (psi,chi1) CMAP, old terminal cosines)
#   topol_bare.top : same, with the terminal backbone torsion terms removed (strip_termini.py)
# usage: bash setup_mg.sh <name>     env: GMX, PY, MEGO (multi-eGO checkout, default ~/Codes/multi-eGO)
set -euo pipefail
NAME=$1
HERE=$(cd "$(dirname "$0")" && pwd)
ROOT=$(cd "${WORK:-$PWD}" && pwd)   # work dir: aa/, mg/ are created here
GMX=${GMX:-gmx_mpi}; PY=${PY:-python}; MEGO=${MEGO:-$HOME/Codes/multi-eGO}
export GMXLIB=$MEGO
IN=$ROOT/mg/inputs/$NAME; RUN=$ROOT/mg/runs/$NAME
mkdir -p "$IN" "$RUN"; cd "$IN"
$PY "$HERE/build.py" "$NAME" pep.pdb
if [[ $NAME == nt_* ]]; then TER="0\n2\n"; else TER="2\n0\n"; fi   # nt: NH3+/PRO-NH2+ + None ; ct: None + COO-
printf "$TER" | $GMX pdb2gmx -f pep.pdb -ff multi-ego-basic -water none -o conf.gro -p topol.top -i posre.itp -ter >pdb2gmx.log 2>&1
cd "$MEGO"
$PY multiego.py --system "$NAME" --egos mg --inputs_dir "$ROOT/mg/inputs" --outputs_dir "$ROOT/mg/mego_out" \
    --explicit_name mg >"$RUN/multiego.log" 2>&1
OUT=$(ls -d "$ROOT/mg/mego_out/$NAME"/mg* | tail -1)
cd "$RUN"
cp "$OUT"/ffnonbonded.itp "$OUT"/meGO.log .
[[ -f "$OUT/coil_cmap.itp" ]] && cp "$OUT/coil_cmap.itp" .
cp "$OUT/topol_mego.top" topol_full.top
$PY "$HERE/strip_termini.py" topol_full.top topol_bare.top >strip.log
cp "$IN/posre.itp" .
$GMX editconf -f "$IN/conf.gro" -o start.gro -box 8 -c >editconf.log 2>&1
cp "$MEGO/tools/coil_cmap/bare_300K.mdp" ff.mdp
for v in full bare; do
    mkdir -p $v
    $GMX grompp -f ff.mdp -c start.gro -p topol_$v.top -o $v/topol.tpr -po $v/mdout.mdp >$v/grompp.out 2>&1
    rm -f $v/mdout.mdp
done
echo "$NAME: $(sed 's/.*removed: //' strip.log)"
