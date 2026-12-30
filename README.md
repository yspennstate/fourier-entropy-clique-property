# The Fourier entropy-influence inequality for the clique property

Yitzchak Shmalo

The Fourier entropy-influence conjecture of Friedgut and Kalai asks that the spectral entropy of a Boolean function be
at most a constant times its total influence. The paper proves it for the monotone graph property "G(n, 1/2) contains
a clique on k vertices", uniformly over all k for which the expected number of such cliques stays bounded, shows that
on the same range the ratio of entropy to influence tends to 4, and gives the biased form in G(n, p) for p at most 1/2.

- [main.pdf](main.pdf), with its source [main.tex](main.tex)
- [code](code): the scripts behind the numerical statements and the checks on small cases
- [logs](logs): their output

## Prior work

The conjecture and its consequence of order log^2 n for monotone graph properties are due to Friedgut and Kalai. The
biased form was proposed by Keller, Mossel and Schlank, who proved a bound with an extra factor that settles cliques
of bounded size. The correlation inequalities used are those of Harris and of Janson, Luczak and Rucinski, the biased
edge-isoperimetric inequality is Kahn and Kalai's, and the induction on coordinates in the appendix follows Gonzalez,
MacManus and Pereyra and Han. References are in the paper.

## Running the scripts

Python 3 with `mpmath` and `numpy`. From this folder:

    python code/check_numbers.py
    python code/clique_biased.py
    python code/clique_biased.py --exact
    python code/clique_downset_bound.py
    python code/clique_vertex_bound.py
    python code/clique_n7_check.py
    python code/hyper_check.py
    python code/biased_isoperimetry_check.py

Put `code` on `PYTHONPATH` for the scripts that import one another. `check_numbers.py` and `clique_n7_check.py` take the
longest, several minutes each.
