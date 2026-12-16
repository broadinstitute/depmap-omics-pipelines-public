import pandas as pd


def format_bin_coverage(cov: pd.DataFrame) -> pd.DataFrame:
    """
    Add the placeholder/derived columns (4-8) that abs2 expects to headerless bin
    coverage.

    :param cov: headerless bin coverage data frame whose columns 0-3 are the bin
        coordinates and the corrected coverage
    :return: copy of `cov` with `mean_frag_len`, `std_frag_len`, `num_frags`,
        `tot_reads`, and `fail_reads` added as columns 4-8
    """
    cov[4] = 1.0  # mean_frag_len
    cov[5] = 1.0  # std_frag_len
    cov[6] = 1.0  # num_frags
    cov[7] = cov[3]  # tot_reads (copy of covcorr column)
    cov[8] = 0.0  # fail_reads

    return cov
