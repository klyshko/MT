# Trajectory viewer

Web viewer for MADDY runs: every monomer is a shaded circle coloured by subunit (alpha/beta) and
nucleotide (GTP/GDP); all replicas play in sync, with GDP-fraction and tube-length charts.

1. Run with per-frame state output, e.g. `runs/disassembly_10x/run.sh`
   (`state_file=dcd/state_<run>.txt`).
2. Pack the data next to the page:

       python3 tools/viewer/make_data.py runs/disassembly_10x initial/xyz_40.pdb tools/viewer/data.json

   (needs numpy: `python3 -m pip install numpy`)
3. Serve and open (browsers block fetch() from file://):

       cd tools/viewer && python3 -m http.server 8000   # then open http://localhost:8000

`index.html` loads `data.json` from its own folder; publish both files together to share it.
