import pandas as pd
import numpy as np
import matplotlib.pyplot as plt
from scipy import stats
import ruptures as rpt
from sklearn.metrics import precision_score, recall_score, f1_score
import warnings
warnings.filterwarnings('ignore')

class ChangePointRetrospectiveAnalyzer:
    """
    Enhanced retrospective AMR analysis using change point detection
    to determine optimal percentile thresholds for early warning signals
    """
    
    def __init__(self):
        self.results = {}
        self.optimal_percentiles = {}
        
    def load_and_prepare_data(self, filepath, start_year=2012):
        """Load and prepare data for change point analysis"""
        df = pd.read_csv(filepath)
        print(f"Loaded {len(df)} records")
        
        # Filter for carbapenems and target pathogens
        carbapenems = ['Imipenem', 'Meropenem']
        target_pathogens = ['Escherichia coli', 'Klebsiella pneumoniae']
        
        df = df[
            (df['antimicrobial'].isin(carbapenems)) &
            (df['pathogen'].isin(target_pathogens))
        ]
        
        # Drop rows with missing critical values
        critical_cols = ['pathogen', 'antimicrobial', 'year', 'country', 'mic_value_mg_per_L', 
                        'isolate_count_absolute', 'isolate_count_cumulative', 'clsi_breakpoint_classification']
        df = df.dropna(subset=critical_cols)
        
        # Filter by start year
        df = df[df['year'] >= start_year]
        
        # Sort for proper analysis
        df = df.sort_values(['pathogen', 'antimicrobial', 'country', 'year', 'mic_value_mg_per_L'])
        
        return df
    
    def calculate_mic_percentile_series(self, df, pathogen, antimicrobial, country, percentile):
        """Calculate MIC percentile values over time for a specific percentile"""
        filtered_df = df[
            (df['pathogen'] == pathogen) &
            (df['antimicrobial'] == antimicrobial) &
            (df['country'] == country)
        ].copy()
        
        if filtered_df.empty:
            return None
        
        results = []
        for year in sorted(filtered_df['year'].unique()):
            year_data = filtered_df[filtered_df['year'] == year].sort_values('mic_value_mg_per_L')
            
            if len(year_data) < 3:
                continue
            
            mic_values = year_data['mic_value_mg_per_L'].values
            cumulative_pct = year_data['isolate_count_cumulative'].values
            
            idx = np.searchsorted(cumulative_pct, percentile, side='left')
            if idx >= len(mic_values):
                idx = len(mic_values) - 1
            
            percentile_value = mic_values[idx]
            results.append({
                'year': year,
                'mic_percentile': percentile_value
            })
        
        return pd.DataFrame(results) if results else None
    
    def detect_change_points(self, series, method='pelt', penalty=1.0):
        """Detect change points in a time series using ruptures library"""
        if len(series) < 8:  # Need minimum data points
            return []
        
        try:
            if method == 'pelt':
                algo = rpt.Pelt(model="rbf").fit(series.values)
            elif method == 'binseg':
                algo = rpt.Binseg(model="rbf").fit(series.values)
            elif method == 'bottomup':
                algo = rpt.BottomUp(model="rbf").fit(series.values)
            else:
                algo = rpt.Pelt(model="rbf").fit(series.values)
            
            change_points = algo.predict(pen=penalty)
            return change_points[:-1]  # Exclude last point (end of series)
        except:
            return []
    
    def identify_resistance_emergence_events(self, df, pathogen, antimicrobial, country):
        """Identify actual resistance emergence events based on CLSI breakpoints"""
        filtered_df = df[
            (df['pathogen'] == pathogen) &
            (df['antimicrobial'] == antimicrobial) &
            (df['country'] == country)
        ].copy()
        
        if filtered_df.empty:
            return []
        
        emergence_events = []
        
        # Calculate resistance rate for each year
        resistance_by_year = {}
        for year in sorted(filtered_df['year'].unique()):
            year_data = filtered_df[filtered_df['year'] == year]
            resistant_count = (year_data['clsi_breakpoint_classification'] == 'Resistant').sum()
            total_count = len(year_data)
            resistance_rate = (resistant_count / total_count) * 100 if total_count > 0 else 0
            resistance_by_year[year] = resistance_rate
        
        # Identify emergence events
        years = sorted(resistance_by_year.keys())
        for i in range(1, len(years)):
            prev_year = years[i-1]
            curr_year = years[i]
            prev_rate = resistance_by_year[prev_year]
            curr_rate = resistance_by_year[curr_year]
            
            # Significant resistance emergence criteria
            if (prev_rate < 5 and curr_rate >= 5) or \
               (curr_rate - prev_rate >= 10) or \
               (prev_rate < 20 and curr_rate >= 20):
                emergence_events.append({
                    'year': curr_year,
                    'prev_year': prev_year,
                    'prev_rate': prev_rate,
                    'curr_rate': curr_rate,
                    'increase': curr_rate - prev_rate
                })
        
        return emergence_events
    
    def evaluate_percentile_performance(self, df, pathogen, antimicrobial, country, 
                                      percentiles=[75, 80, 85, 90, 95, 97, 99]):
        """Evaluate which percentile provides the best early warning signals"""
        
        emergence_events = self.identify_resistance_emergence_events(df, pathogen, antimicrobial, country)
        if not emergence_events:
            return None
        
        percentile_performance = {}
        
        for percentile in percentiles:
            # Get MIC percentile series
            percentile_df = self.calculate_mic_percentile_series(df, pathogen, antimicrobial, country, percentile)
            if percentile_df is None or len(percentile_df) < 5:
                continue
            
            # Detect change points
            change_points = self.detect_change_points(percentile_df['mic_percentile'])
            
            # Evaluate prediction performance
            true_positives = 0
            false_positives = 0
            false_negatives = 0
            lead_times = []
            
            for event in emergence_events:
                event_year = event['year']
                
                # Check if change point detected before emergence
                predicted = False
                for cp_idx in change_points:
                    if cp_idx < len(percentile_df):
                        cp_year = percentile_df.iloc[cp_idx]['year']
                        if cp_year < event_year:
                            lead_time = event_year - cp_year
                            if 1 <= lead_time <= 3:  # 1-3 year lead time
                                true_positives += 1
                                lead_times.append(lead_time)
                                predicted = True
                                break
                
                if not predicted:
                    false_negatives += 1
            
            # Calculate false positives (change points not leading to emergence)
            total_change_points = len(change_points)
            false_positives = max(0, total_change_points - true_positives)
            
            # Calculate metrics
            if true_positives + false_positives > 0:
                precision = true_positives / (true_positives + false_positives)
            else:
                precision = 0
            
            if true_positives + false_negatives > 0:
                recall = true_positives / (true_positives + false_negatives)
            else:
                recall = 0
            
            if precision + recall > 0:
                f1 = 2 * (precision * recall) / (precision + recall)
            else:
                f1 = 0
            
            percentile_performance[percentile] = {
                'true_positives': true_positives,
                'false_positives': false_positives,
                'false_negatives': false_negatives,
                'precision': precision,
                'recall': recall,
                'f1_score': f1,
                'avg_lead_time': np.mean(lead_times) if lead_times else 0,
                'change_points': change_points,
                'percentile_df': percentile_df
            }
        
        return percentile_performance
    
    def find_optimal_percentile(self, percentile_performance):
        """Find the optimal percentile based on F1 score and lead time"""
        if not percentile_performance:
            return None
        
        # Find percentile with highest F1 score
        best_f1 = -1
        best_percentile = None
        
        for percentile, metrics in percentile_performance.items():
            if metrics['f1_score'] > best_f1:
                best_f1 = metrics['f1_score']
                best_percentile = percentile
            # Tie-breaking rule: prefer higher percentile for higher sensitivity to shifts
            elif metrics['f1_score'] == best_f1 and percentile > best_percentile:
                best_percentile = percentile

        return best_percentile
    
    def analyze_combination(self, df, pathogen, antimicrobial, country):
        """Analyze a specific combination to find optimal percentile and evaluate performance"""
        print(f"\n=== Analyzing {pathogen} - {antimicrobial} - {country} ===")
        
        # Evaluate different percentiles
        percentile_performance = self.evaluate_percentile_performance(
            df, pathogen, antimicrobial, country, percentiles=[75, 85, 90, 95, 97]
        )
        
        if not percentile_performance:
            print("Insufficient data for analysis")
            return None
        
        # Find optimal percentile
        optimal_percentile = self.find_optimal_percentile(percentile_performance)
        
        # Store results
        self.results[(pathogen, antimicrobial, country)] = {
            'pathogen': pathogen,
            'antimicrobial': antimicrobial,
            'country': country,
            'optimal_percentile': optimal_percentile,
            'percentile_performance': percentile_performance,
            'emergence_events': self.identify_resistance_emergence_events(df, pathogen, antimicrobial, country)
        }
        
        # Print performance summary
        print(f"\nPerformance by percentile:")
        for percentile in sorted(percentile_performance.keys()):
            metrics = percentile_performance[percentile]
            print(f"  {percentile}th: F1={metrics['f1_score']:.3f}, "
                  f"Precision={metrics['precision']:.3f}, "
                  f"Recall={metrics['recall']:.3f}, "
                  f"Avg Lead={metrics['avg_lead_time']:.1f}y")
        
        print(f"\nOptimal percentile for {country}: {optimal_percentile}th")
        
        # Visualize optimal percentile results
        if optimal_percentile:
            self.visualize_optimal_analysis(self.results[(pathogen, antimicrobial, country)])
        
        return self.results[(pathogen, antimicrobial, country)]
    
    def visualize_optimal_analysis(self, result):
        """Visualize the optimal percentile analysis results"""
        optimal_percentile = result['optimal_percentile']
        metrics = result['percentile_performance'][optimal_percentile]
        percentile_df = metrics['percentile_df']
        
        fig, ax1 = plt.subplots(figsize=(12, 7))
        
        # Plot 1: MIC percentile trend with change points
        ax1.plot(percentile_df['year'], percentile_df['mic_percentile'], 
                marker='o', linewidth=2, label=f'{optimal_percentile}th Percentile MIC')
        
        # Mark detected change points
        for cp_idx in metrics['change_points']:
            if cp_idx < len(percentile_df):
                cp_year = percentile_df.iloc[cp_idx]['year']
                ax1.axvline(x=cp_year, color='red', linestyle='--', alpha=0.8, label='Detected Change Point')

        # Mark actual resistance emergence events
        for event in result['emergence_events']:
            ax1.axvline(x=event['year'], color='green', linestyle=':', alpha=0.8, label='Resistance Emergence')

        ax1.set_xlabel('Year')
        ax1.set_ylabel('MIC Value (mg/L)')
        ax1.set_yscale('log')
        ax1.set_title(f'{result["pathogen"]} - {result["antimicrobial"]} - {result["country"]}\nOptimal Percentile: {optimal_percentile}th')
        
        # Create a secondary y-axis for resistance rate
        ax2 = ax1.twinx()
        resistance_rates = []
        years = []
        for event in result['emergence_events']:
            years.append(event['prev_year'])
            resistance_rates.append(event['prev_rate'])
        years.append(result['emergence_events'][-1]['year'])
        resistance_rates.append(result['emergence_events'][-1]['curr_rate'])
        
        ax2.plot(years, resistance_rates, color='purple', linestyle='--', marker='x', label='Resistance Rate (%)')
        ax2.set_ylabel('Resistance Rate (%)')
        
        # Consolidate legends
        lines, labels = ax1.get_legend_handles_labels()
        lines2, labels2 = ax2.get_legend_handles_labels()
        # Remove duplicate labels
        unique_labels = {}
        for line, label in zip(lines + lines2, labels + labels2):
            if label not in unique_labels:
                unique_labels[label] = line
        ax1.legend(unique_labels.values(), unique_labels.keys(), loc='upper left')

        ax1.grid(True, which="both", ls="--", alpha=0.4)
        plt.tight_layout()
        filename = f'optimal_prediction_{result["pathogen"]}_{result["antimicrobial"]}_{result["country"]}.png'.replace(' ', '_')
        plt.savefig(filename, dpi=150)
        plt.close()
        print(f"  Saved visualization: {filename}")

def main():
    """Main analysis pipeline"""
    analyzer = ChangePointRetrospectiveAnalyzer()
    
    df = analyzer.load_and_prepare_data('data.csv', start_year=2012)
    print(f"Prepared {len(df)} records for analysis")
    
    combinations = [
        ('Escherichia coli', 'Imipenem', 'Israel'),
        ('Escherichia coli', 'Meropenem', 'Israel'),
        ('Klebsiella pneumoniae', 'Imipenem', 'Israel'),
        ('Klebsiella pneumoniae', 'Meropenem', 'Israel'),
        ('Escherichia coli', 'Imipenem', 'South Africa'),
        ('Escherichia coli', 'Meropenem', 'South Africa'),
        ('Klebsiella pneumoniae', 'Imipenem', 'South Africa'),
        ('Klebsiella pneumoniae', 'Meropenem', 'South Africa'),
    ]
    
    for pathogen, antimicrobial, country in combinations:
        analyzer.analyze_combination(df, pathogen, antimicrobial, country)

if __name__ == "__main__":
    main()
