# Trajectory viewer

Web viewer for MADDY runs: every monomer is a shaded circle coloured by subunit (alpha/beta) and
nucleotide (GTP/GDP); all replicas play in sync, with GDP-fraction and tube-length charts.

**Browse run folders (recommended):**

    python3 tools/viewer/serve.py        # then open http://localhost:8000

The page lists every folder under `runs/` and `examples/` that has `dcd/traj_*.dcd` (newest first,
marked *running* if a frame was written in the last 3 minutes). Pick one, choose how many frames
to load (spread evenly over the run) and press **Load**; press Load again to pick up new frames of
a running simulation. The template PDB comes from the run's `coordinates_xyz` (run.log override
or config.conf). The length chart uses the contact-graph attached length (`lattice_<k>.dat`) when
the run has it, else `mt_len.dat`. Without `state_file=dcd/state_<run>.txt` beads are drawn GTP.
The server listens on 127.0.0.1 only.

**Static page (to publish or share):** pack one run into `data.json` and serve the folder.

1. Run with per-frame state output, e.g. `runs/disassembly_10x/run.sh`
   (`state_file=dcd/state_<run>.txt`).
2. Pack the data next to the page:

       python3 tools/viewer/make_data.py runs/disassembly_10x tools/viewer/data.json 300

   (needs numpy: `python3 -m pip install numpy`)
3. Serve and open (browsers block fetch() from file://):

       cd tools/viewer && python3 -m http.server 8000   # then open http://localhost:8000

`index.html` loads `data.json` from its own folder; publish both files together to share it.
