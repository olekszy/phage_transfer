import pandas as pd
import re

def tidy_phage_taxonomy(df, taxonomy_col='phage_taxonomy'):
    """
    Add tidy taxonomy columns to a dataset containing phage taxonomies.
    
    This function extracts taxonomic ranks from ICTV taxonomy strings and creates
    separate columns for each rank following the 15-rank ICTV hierarchy:
    Realm, Subrealm, Kingdom, Subkingdom, Phylum, Subphylum, Class, Subclass,
    Order, Suborder, Family, Subfamily, Genus, Subgenus, Species
    
    Parameters:
    -----------
    df : pandas.DataFrame or pandas.Series
        DataFrame containing taxonomy data, or Series with taxonomy strings
    taxonomy_col : str, default='phage_taxonomy'
        Name of the column containing taxonomy strings (ignored if df is a Series)
    
    Returns:
    --------
    pandas.DataFrame
        DataFrame with original data plus new columns for each taxonomic rank
    
    Examples:
    ---------
    >>> data = pd.DataFrame({
    ...     'phage_taxonomy': ['Viruses Duplodnaviria Heunggongvirae Uroviricota Caudoviricetes Kyanoviridae Gibbetvirus Gibbetvirus rsm4'],
    ...     'count': [207]
    ... })
    >>> result = tidy_phage_taxonomy(data)
    """
    
    # Convert Series to DataFrame if needed
    if isinstance(df, pd.Series):
        working_df = df.to_frame(name=taxonomy_col)
        was_series = True
    else:
        working_df = df.copy()
        was_series = False
    
    # Define ICTV taxonomic ranks in order
    ranks = [
        'Realm', 'Subrealm', 'Kingdom', 'Subkingdom', 
        'Phylum', 'Subphylum', 'Class', 'Subclass',
        'Order', 'Suborder', 'Family', 'Subfamily', 
        'Genus', 'Subgenus', 'Species'
    ]
    
    # Common ICTV suffix patterns for automatic rank detection
    rank_suffixes = {
        'viria': 'Realm',          # e.g., Duplodnaviria, Riboviria
        'virae': 'Kingdom',        # e.g., Heunggongvirae
        'viricota': 'Phylum',      # e.g., Uroviricota
        'viricetes': 'Class',      # e.g., Caudoviricetes
        'virales': 'Order',        # e.g., Caudovirales (less common now)
        'viridae': 'Family',       # e.g., Kyanoviridae, Autographiviridae
        'virinae': 'Subfamily',    # e.g., Studiervirinae
        'virus': 'Genus',          # e.g., Gibbetvirus, Troedvirus
    }
    
    def clean_taxonomy_string(tax_string):
        """Remove non-taxonomic text from taxonomy strings"""
        if pd.isna(tax_string):
            return ''
        
        # Remove dates and numbers at the beginning
        tax_string = re.sub(r'^\d{2}-[A-Z]{3}-\d{4},?\s*', '', str(tax_string))
        tax_string = re.sub(r'^\d+,?\s*', '', tax_string)
        
        # Remove date annotations and other metadata
        tax_string = re.sub(r',On\s+.*$', '', tax_string)
        tax_string = re.sub(r',This\s+project.*$', '', tax_string)
        tax_string = re.sub(r'PROVISIONAL\s+REFSEQ:.*$', '', tax_string)
        
        return tax_string.strip()
    
    def detect_rank(taxon_name):
        """Detect taxonomic rank based on ICTV naming conventions"""
        if pd.isna(taxon_name) or taxon_name == '':
            return None
        
        # Check for rank suffixes
        for suffix, rank in rank_suffixes.items():
            if taxon_name.endswith(suffix):
                return rank
        
        # Special case for "Viruses" - this is the superkingdom/domain
        if taxon_name == 'Viruses':
            return 'Domain'
        
        return None
    
    def parse_taxonomy(tax_string):
        """Parse taxonomy string and return dictionary of ranks"""
        tax_dict = {rank: None for rank in ranks}
        
        # Clean the string
        clean_tax = clean_taxonomy_string(tax_string)
        
        if not clean_tax or clean_tax == '':
            return tax_dict
        
        # Split by spaces to get individual taxa
        taxa = clean_tax.split()
        
        # Remove 'Viruses' if it's the first element (it's always present)
        if taxa and taxa[0] == 'Viruses':
            taxa = taxa[1:]
        
        # Parse each taxon
        current_rank_idx = 0
        for taxon in taxa:
            detected_rank = detect_rank(taxon)
            
            if detected_rank and detected_rank in ranks:
                rank_idx = ranks.index(detected_rank)
                tax_dict[detected_rank] = taxon
                current_rank_idx = rank_idx + 1
        
        return tax_dict
    
    # Parse taxonomies and create new columns
    taxonomy_data = working_df[taxonomy_col].apply(parse_taxonomy)
    taxonomy_df = pd.DataFrame(taxonomy_data.tolist())
    
    # Combine with original data
    result_df = pd.concat([working_df, taxonomy_df], axis=1)
    
    # Return Series if input was Series
    if was_series:
        return result_df
    
    return result_df

