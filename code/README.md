# Code

Five self-contained Python 3 programs. They use only the standard library. Probabilities, incentives, least equilibria and payoff losses are computed in exact rational arithmetic (`fractions.Fraction`); entropies are natural logarithms evaluated in floating point. No program reads or writes data files and none uses the network. The saved output of each program is in `outputs/`, under the name of the program.

The asymptotic statements of the paper are established by its proofs. The programs check finite instances of the constructions and show that they meet the upper bounds; no program tests a lower bound, Theorem 1, or the lower half of Theorem 4.

Run times below were measured with Python 3.11 on a Windows 11 laptop. Run every command from this folder.

## check_entropy_construction.py

Command: `python3 -I check_entropy_construction.py` (about 3 to 4.5 minutes).

What it checks: builds the payoff table of the depth-d game of Section 4 and lists every ordered adoption path, outsiders included, for d = 2 and 3 (455 and 19,570 paths), confirming the score maximizers used in the proof of Lemma 3. Builds the construction of Section 4 with unequal tier counts at eight fixed parameter choices (d = 2 to 5), weak and strict, and checks the exact prior, the activation gains, the obedience of the low labels and that the least equilibrium, computed from all-low, is the intended one; then prints E_max, E_J, E_sum and the order-1/2 Renyi entropy of the largest marginal. Checks the mass identities of the example with no first high label.

What it does not check: the parameters are fixed small counts, not tied to eps, so the printed entropies say nothing about the rates; Lemma 3 for d >= 4; the obedience of the low labels in the example with no first high label.

Last line of output: `Unequal-tier exact prior and smallest equilibrium, entropy displays, and reverse-order checks PASS`.

## check_geometric_compiler.py

Command: `python3 -I check_geometric_compiler.py` (under a minute).

What it checks: an exact fixed-offset determinant, -3 X^2 (X-1)^2, a control taken from the sister text (no statement of this paper uses it). For one two-player game it builds the binding rows, the polynomial kernel q(X) with M(X)q(X) = 0, the geometric start times of Theorem 2 truncated at two lengths, and a strict repair of the boundary, and checks that every ordered gain is strictly positive and that the low labels are obedient.

What it does not check: it computes no entropy; it covers one game only.

Last line of output: `Open logarithmic control: exact exposure, signed kernel and actual strict repair PASS`.

## check_hierarchy_entropy.py

Command: `python3 -I check_hierarchy_entropy.py` (about 1 minute).

What it checks: the game of Section 4 for any d, written from the text and sharing no code with the other programs. Part 1 builds strict finite experiments along the Shannon schedule of the proof (d = 2 for eps = 1e-2 to 1e-5, d = 3 for eps = 1e-3 to 1e-5), computes the least equilibrium exactly from all-low and the exact loss, asserts 0 < loss <= eps, and prints E_max - 2pL_d (0.76 to 0.83), E_sum - 4pL_d (2.09 to 2.37) and E_J - 2pL_d (1.25 to 1.40). Part 1b runs the order-1/2 schedule of Theorem 4 (d = 2 and 3, eps down to 1e-6): the largest marginal H_{1/2} minus (r^(d-1)/S_d) log(1/eps) stays bounded. Part 2 evaluates the weak construction in closed form for eps = 10^(-k), k up to 10^12: E_max - 2pL_d stays between 0.83 and 0.89 for d = 2, 0.77 and 0.98 for d = 3, and 0.71 and 0.85 for d = 4.

What it does not check: lower bounds; Renyi orders other than 1/2. Strictness uses a fixed rational decrement at each step instead of the factor xi of the text (the same idea). For d = 3 and 4 the iterated logarithm stays below 2, so the output shows only that the differences stay bounded.

Last line of output: `total time 68.6s` (the time varies).

## check_lower_bound_search.py

Command: `python3 -I check_lower_bound_search.py` (about 12 minutes). Needs `check_hierarchy_entropy.py` in the same folder.

What it checks: for d = 2 and eps = 1e-3 and 1e-4, a grid over the tier count r_1 and the number m of main steps, and random merges of adjacent labels of A or B (60 and 25 tries), each with the exact least equilibrium, looking for loss <= eps with a lower worst-recipient entropy. The best grid point is below the schedule of the text by 0.078 and 0.064 nats; no merge was accepted. It also measures the ratios of the cut bounds of Lemma 3 on every experiment (at most 2.03 and 0.667).

What it does not check: it is not a search over all experiments, and it cannot refute an asymptotic bound with an unspecified constant.

Last line of output: `time 715.2s` (the time varies).

## check_generic_geometric.py

Command: `python3 -I check_generic_geometric.py` (about 16 minutes).

What it checks: 20 random two-player, two-state games with binding rows. For each game it builds the adjugate kernel and the geometric start times of Theorem 2, truncates at increasing lengths, repairs the boundary and recomputes the least equilibrium exactly. The total variation error to the target falls geometrically, to about 1e-8, while E_max and E_J converge.

What it does not check: one payoff template only; generic full rank over all payoff tables is not tested.

Last line of output: `time 984.5s` (the time varies).
