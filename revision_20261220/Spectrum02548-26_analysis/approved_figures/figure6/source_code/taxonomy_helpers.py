import pandas as pd
import re

def tidy_phage_taxonomy(df, taxonomy_col='phage_taxonomy'):
    if isinstance(df, pd.Series):
        working_df = df.to_frame(name=taxonomy_col)
        was_series = True
    else:
        working_df = df.copy()
        was_series = False
    ranks = ['Realm', 'Subrealm', 'Kingdom', 'Subkingdom', 'Phylum', 'Subphylum', 'Class', 'Subclass', 'Order', 'Suborder', 'Family', 'Subfamily', 'Genus', 'Subgenus', 'Species']
    rank_suffixes = {'viria': 'Realm', 'virae': 'Kingdom', 'viricota': 'Phylum', 'viricetes': 'Class', 'virales': 'Order', 'viridae': 'Family', 'virinae': 'Subfamily', 'virus': 'Genus'}

    def clean_taxonomy_string(tax_string):
        if pd.isna(tax_string):
            return ''
        tax_string = re.sub('^\\d{2}-[A-Z]{3}-\\d{4},?\\s*', '', str(tax_string))
        tax_string = re.sub('^\\d+,?\\s*', '', tax_string)
        tax_string = re.sub(',On\\s+.*$', '', tax_string)
        tax_string = re.sub(',This\\s+project.*$', '', tax_string)
        tax_string = re.sub('PROVISIONAL\\s+REFSEQ:.*$', '', tax_string)
        return tax_string.strip()

    def detect_rank(taxon_name):
        if pd.isna(taxon_name) or taxon_name == '':
            return None
        for suffix, rank in rank_suffixes.items():
            if taxon_name.endswith(suffix):
                return rank
        if taxon_name == 'Viruses':
            return 'Domain'
        return None

    def parse_taxonomy(tax_string):
        tax_dict = {rank: None for rank in ranks}
        clean_tax = clean_taxonomy_string(tax_string)
        if not clean_tax or clean_tax == '':
            return tax_dict
        taxa = clean_tax.split()
        if taxa and taxa[0] == 'Viruses':
            taxa = taxa[1:]
        current_rank_idx = 0
        for taxon in taxa:
            detected_rank = detect_rank(taxon)
            if detected_rank and detected_rank in ranks:
                rank_idx = ranks.index(detected_rank)
                tax_dict[detected_rank] = taxon
                current_rank_idx = rank_idx + 1
        return tax_dict
    taxonomy_data = working_df[taxonomy_col].apply(parse_taxonomy)
    taxonomy_df = pd.DataFrame(taxonomy_data.tolist())
    result_df = pd.concat([working_df, taxonomy_df], axis=1)
    if was_series:
        return result_df
    return result_df
