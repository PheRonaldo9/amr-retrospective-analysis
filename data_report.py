import pandas as pd

def missing_values_report(filepath):
    """
    Load the dataset and generate a missing values report focusing on:
    - Missing resistance breakpoints per year
    - Missing antimicrobial values
    - Other relevant missing data
    """
    try:
        df = pd.read_csv(filepath)
        print(f"Loaded dataset with {len(df)} records")
        
        # Overall missing values count
        missing_counts = df.isnull().sum()
        print("Overall missing values per column:")
        print(missing_counts)
        
        # Missing resistance breakpoints per year
        if 'clsi_breakpoint_classification' in df.columns and 'year' in df.columns:
            missing_breakpoints = df[df['clsi_breakpoint_classification'].isnull()]
            missing_breakpoints_by_year = missing_breakpoints.groupby('year').size()
            print("\nMissing resistance breakpoints per year:")
            print(missing_breakpoints_by_year)
        
        # Missing antimicrobial values
        if 'antimicrobial' in df.columns:
            missing_antimicrobial = df[df['antimicrobial'].isnull()]
            print(f"\nNumber of records with missing antimicrobial: {len(missing_antimicrobial)}")
        
        # Additional relevant missing data
        # For example, missing mic_value_mg_per_L
        if 'mic_value_mg_per_L' in df.columns:
            missing_mic = df[df['mic_value_mg_per_L'].isnull()]
            print(f"\nNumber of records with missing MIC values: {len(missing_mic)}")
        
        # Summary of missingness by pathogen, antimicrobial, country, year
        group_cols = ['pathogen', 'antimicrobial', 'country', 'year']
        missing_summary = df[group_cols + ['clsi_breakpoint_classification', 'mic_value_mg_per_L']].isnull().groupby(group_cols).sum()
        print("\nSummary of missing breakpoints and MIC values by group:")
        print(missing_summary[missing_summary.sum(axis=1) > 0])
        
        # Summary of resistance breakpoints by year (dynamic breakpoints)
        if 'clsi_breakpoint_classification' in df.columns and 'year' in df.columns:
            breakpoint_counts = df.groupby(['year', 'clsi_breakpoint_classification']).size().unstack(fill_value=0)
            print("\nSummary of resistance breakpoint classifications by year:")
            print(breakpoint_counts)
        
        # Detailed presence of resistant classification per year for each pathogen, antimicrobial, country
        if all(col in df.columns for col in ['pathogen', 'antimicrobial', 'country', 'year', 'clsi_breakpoint_classification']):
            resistant_presence = df[df['clsi_breakpoint_classification'] == 'Resistant'].groupby(
                ['year', 'pathogen', 'antimicrobial', 'country']
            ).size().unstack(fill_value=0)
            print("\nPresence of resistant classification per year for each pathogen, antimicrobial, country:")
            print(resistant_presence)
        
        # Identify years where cumulative is 100 but classification is susceptible (drug not resistant that year)
        if all(col in df.columns for col in ['year', 'clsi_breakpoint_classification', 'isolate_count_cumulative']):
            susceptible_cumulative_100 = df[
                (df['clsi_breakpoint_classification'] == 'Susceptible') &
                (df['isolate_count_cumulative'] == 100)
            ].groupby(['year', 'pathogen', 'antimicrobial', 'country']).size()
            print("\nYears where cumulative is 100 but classification is Susceptible (drug not resistant that year):")
            print(susceptible_cumulative_100)
        
    except Exception as e:
        print(f"Error generating missing values report: {e}")

if __name__ == "__main__":
    missing_values_report('data.csv')
