# Harbour study (free-standing)

Simulates a harbour's history on a free-standing piece of coast, then checks it against the world shape.
It proves the method. Its geography does not fit the world shape; BRIEF.md sets out the rebuild.

    gcc -O3 -march=native -shared -fPIC -o liberode.so erode.c -lm
    python3 harbour_sim.py    # -> stages.npz (not in git)
    python3 render.py         # -> harbour_sim.png, harbour_history.png, harbour_sim_metrics.json
    python3 fit_check.py      # -> harbour_fit_check.png, fit_check.json (run the layout study first)

Needs numpy, scipy, pillow, matplotlib and scikit-image. `labels.json` holds map label positions in km.
