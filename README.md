# CROCO biogeochemical coupling: D0 Red Sea parent

Adding biogeochemistry to the D0 central Red Sea parent model: first a simple
NPZD model (CROCO `BIO_NChlPZD` with oxygen), later PISCES.

- [Plan and tests](docs/PLAN.md)
- [Results log](docs/RESULTS.md)
- Ibex scripts, one folder per round: [`ibex/`](ibex/)
- General lessons for other cases: the skeleton's
  [NPZD coupling guide](https://github.com/GageMele/croco-skeleton/blob/main/docs/BIOGEOCHEMISTRY_NPZD.md)

The physics setup this builds on is in
[croco-parent-D0](https://github.com/GageMele/croco-parent-D0) (D0 case) and
[croco-skeleton](https://github.com/GageMele/croco-skeleton) (general workflow).
Biology runs use their own executable, folders and restarts; the physics
reference runs are never changed.

## How the rounds work

Each round is a folder under `ibex/` with a `*_paste.txt` file. Paste it into an
Ibex login shell: it writes the round's scripts into
`/ibex/project/c2383/CROCO_SETUP/WORK/D0_NPZD_R1`, runs any read-only checks and
submits any jobs. Paste the printed output back into the project thread.

| Round | What it does | State |
|---|---|---|
| G1 | Read-only inventory; NPZD build from the R4 source | Done; build compiled, check too strict |
| G2 | Bio input code; Copernicus BGC and WOA23 download for 2023 | Done; download 56773859 |
| G3 | Corrected build; NPZD start and boundary files; 5-day smoke, restart and cost test | Cost 1.31x, restart exact, physics unchanged; negative NO3 traced to vertical splines (G3c-f) |
| G3g | NPZD build with FCT vertical advection for bio tracers only; 5-day smoke rerun; physics inventory check | Build OK; smoke NaN from step 1 (unguarded 0/0 in FCT.h); drift follows physics |
| G3h | FCT limiter divisions guarded; NaN census of G3g run B; smoke rerun | No NaN; cost 1.14x; physics identical; restart exact; NO3 negatives halved, not gone |
| G3i | Read-only: predictor-step vertical advection source; negatives by depth and record | Done: predictor uses unlimited splines |
| G3j | Upwind predictor vertical flux for bio tracers; build and smoke | NO3 negatives 23,106 -> 7,081; rest from horizontal WENO5 |
| G3k | Column-conserving positivity fix for bio tracers; build and smoke | Pass (19 NO3 points at -0.0005; physics identical; restart exact; 1.15x) |
| G4 | One-year 2023 pilot: 12 bio boundary files, 12 chained months, per-month checks (continuity, physics vs base chain, bio stats) | Submitted 6 Dec: inputs array 57328089, months 57328090-57328101 (build 57140579) |

Every round also gives the exact upload and run commands. The pattern, from
Windows PowerShell with the files in Downloads:

```powershell
scp "$env:USERPROFILE\Downloads\g3_paste.txt" meleg@ilogin.ibex.kaust.edu.sa:/ibex/project/c2383/CROCO_SETUP/WORK/D0_NPZD_R1/
```

then on Ibex:

```bash
cd /ibex/project/c2383/CROCO_SETUP/WORK/D0_NPZD_R1
sed -i 's/\r$//' g3_paste.txt          # strip Windows line endings
bash g3_paste.txt 2>&1 | tee $HOME/d0_npzd_g3_paste.txt
```

Ibex paths: work folder `$ROOT/WORK/D0_NPZD_R1`, builds
`$ROOT/BUILDS/CROCO_PARENT_D0/D0_NPZD_R1_MPI96_12X8/<job>`, with
`ROOT=/ibex/project/c2383/CROCO_SETUP`.
