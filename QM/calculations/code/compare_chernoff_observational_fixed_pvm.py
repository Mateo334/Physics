"""Plot classical POVM-outcome Chernoff observational entropy with backaction.

Reuses exactly the preparations and evolution in the earlier quantum-Chernoff
comparison, but evaluates the user's classical outcome-distribution definition.
"""

from compare_chernoff_fixed_pvm_backaction import main

if __name__ == "__main__":
    main(observational=True)
