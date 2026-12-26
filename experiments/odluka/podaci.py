"""Skup Loans i grupe za proveru odluke."""
from functools import lru_cache

import numpy as np
import pandas as pd

from experiments.parovi.run import PODACI

# Atributi poznati u trenutku odluke i njihov povoljan smer: +1 vece je bolje, -1 manje je bolje.
SMER = {
    "annual_income": 1, "debt_to_income": -1, "earliest_credit_line": -1, "inquiries_last_12m": -1,
    "total_credit_lines": 1, "open_credit_lines": 1, "total_credit_limit": 1, "total_credit_utilized": -1,
    "current_installment_accounts": -1, "accounts_opened_24m": -1, "num_active_debit_accounts": -1,
    "total_debit_limit": 1, "num_total_cc_accounts": 1, "num_open_cc_accounts": 1,
    "num_cc_carrying_balance": -1, "num_mort_accounts": 1, "account_never_delinq_percent": 1,
    "loan_amount": -1, "interest_rate": -1, "installment": -1,
}


@lru_cache(None)
def krediti():
    """Matrica u kojoj je manja vrednost uvek povoljnija, i savezna drzava kao grupa."""
    d = pd.read_csv(PODACI / "loans.csv").dropna(subset=list(SMER))
    return -d[list(SMER)].to_numpy(float) * np.array(list(SMER.values())), d["state"].to_numpy()
