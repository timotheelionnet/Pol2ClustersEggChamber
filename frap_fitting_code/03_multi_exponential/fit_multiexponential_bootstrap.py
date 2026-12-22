import pandas as pd
import numpy as np
from scipy.optimize import curve_fit
import matplotlib.pyplot as plt
import os
from scipy import stats
import seaborn as sns

def get_csv_file_selection(dataset_label="Dataset"):
    """Interactive CSV file selection"""
    
    print(f"\n{'='*60}")
    print(f"CSV FILE SELECTION - {dataset_label}")
    print("="*60)
    
    # Get current directory
    current_dir = os.getcwd()
    print(f"Current directory: {current_dir}")
    
    # Find all CSV files in current directory
    csv_files = [f for f in os.listdir('.') if f.lower().endswith('.csv')]
    
    if not csv_files:
        print("No CSV files found in current directory!")
        
        # Ask for manual path input
        while True:
            manual_path = input("Enter the full path to your CSV file: ").strip()
            if os.path.exists(manual_path) and manual_path.lower().endswith('.csv'):
                return manual_path
            else:
                print("File not found or not a CSV file. Please try again.")
    
    # Show available CSV files
    print(f"\nFound {len(csv_files)} CSV file(s):")
    print("-" * 40)
    for i, csv_file in enumerate(csv_files, 1):
        file_size = os.path.getsize(csv_file)
        file_size_kb = file_size / 1024
        print(f"{i:2d}. {csv_file:<30} ({file_size_kb:.1f} KB)")
    
    print(f"{len(csv_files)+1:2d}. Enter custom file path")
    print(f"{len(csv_files)+2:2d}. Browse parent directory")
    
    while True:
        try:
            choice = input(f"\nSelect file (1-{len(csv_files)+2}): ").strip()
            choice_num = int(choice)
            
            if 1 <= choice_num <= len(csv_files):
                selected_file = csv_files[choice_num - 1]
                print(f"Selected: {selected_file}")
                return selected_file
            
            elif choice_num == len(csv_files) + 1:
                # Custom path input
                while True:
                    custom_path = input("Enter the full path to your CSV file: ").strip()
                    if os.path.exists(custom_path) and custom_path.lower().endswith('.csv'):
                        return custom_path
                    else:
                        print("File not found or not a CSV file. Please try again.")
            
            elif choice_num == len(csv_files) + 2:
                # Browse parent directory
                parent_dir = os.path.dirname(current_dir)
                print(f"\nChecking parent directory: {parent_dir}")
                parent_csv_files = []
                
                try:
                    for f in os.listdir(parent_dir):
                        if f.lower().endswith('.csv'):
                            parent_csv_files.append(os.path.join(parent_dir, f))
                    
                    if parent_csv_files:
                        print(f"Found {len(parent_csv_files)} CSV file(s) in parent directory:")
                        for i, csv_file in enumerate(parent_csv_files, 1):
                            file_name = os.path.basename(csv_file)
                            file_size = os.path.getsize(csv_file)
                            file_size_kb = file_size / 1024
                            print(f"{i:2d}. {file_name:<30} ({file_size_kb:.1f} KB)")
                        
                        parent_choice = input(f"Select file from parent directory (1-{len(parent_csv_files)}) or 'back': ").strip()
                        
                        if parent_choice.lower() == 'back':
                            continue
                        
                        try:
                            parent_choice_num = int(parent_choice)
                            if 1 <= parent_choice_num <= len(parent_csv_files):
                                selected_file = parent_csv_files[parent_choice_num - 1]
                                print(f"Selected: {selected_file}")
                                return selected_file
                        except ValueError:
                            print("Invalid choice!")
                    else:
                        print("No CSV files found in parent directory.")
                        continue
                except OSError:
                    print("Cannot access parent directory.")
                    continue
            
            else:
                print(f"Invalid choice! Please enter a number between 1 and {len(csv_files)+2}")
                
        except ValueError:
            print("Invalid input! Please enter a number.")

def preview_csv_file(csv_file):
    """Preview the selected CSV file structure"""
    
    print(f"\n{'='*60}")
    print(f"PREVIEWING: {os.path.basename(csv_file)}")
    print("="*60)
    
    try:
        # Read first few rows to understand structure
        df_preview = pd.read_csv(csv_file, header=None, nrows=10)
        
        print(f"File dimensions: {df_preview.shape[0]} rows × {df_preview.shape[1]} columns (showing first 10 rows)")
        print(f"File size: {os.path.getsize(csv_file)/1024:.1f} KB")
        
        print("\nFirst few rows:")
        print("-" * 50)
        
        # Display with proper formatting
        for i, row in df_preview.iterrows():
            row_str = "  ".join([f"{val:>8.3f}" if pd.notna(val) and isinstance(val, (int, float)) 
                                else f"{str(val):>8}" for val in row.values[:min(6, len(row))]])
            if df_preview.shape[1] > 6:
                row_str += "  ..."
            print(f"Row {i:2d}: {row_str}")
        
        # Check if it looks like wide format
        if df_preview.shape[1] > 3:
            print(f"\n✓ Detected WIDE FORMAT: Multiple experiments in columns")
            print(f"  Expected: Column 0 = time, Columns 1-{df_preview.shape[1]-1} = experiments")
        else:
            print(f"\n✓ Detected STANDARD FORMAT: Single experiment")
        
        # Ask for confirmation
        confirm = input(f"\nProceed with this file? (y/n): ").strip().lower()
        if confirm in ['y', 'yes']:
            return True
        else:
            return False
            
    except Exception as e:
        print(f"Error reading file: {e}")
        return False

def load_multiple_experiments(csv_file):
    """
    Load multiple FRAP experiments from a CSV file
    Expected format: Column 0 = time, Columns 1+ = different experiments
    """
    
    try:
        # Read the CSV file
        df = pd.read_csv(csv_file, header=None)
        
        # First column is time, rest are experiments
        time_col = df.iloc[:, 0].values
        
        experiments = []
        for col_idx in range(1, df.shape[1]):
            intensity_col = df.iloc[:, col_idx].values
            
            # Create DataFrame for this experiment
            exp_df = pd.DataFrame({
                'x': time_col,
                'y': intensity_col
            })
            
            # Remove rows with NaN values
            exp_df = exp_df.dropna()
            
            if len(exp_df) > 0:  # Only add if we have data
                experiments.append(exp_df)
        
        print(f"Loaded {len(experiments)} experiments from {os.path.basename(csv_file)}")
        return experiments
        
    except Exception as e:
        raise ValueError(f"Error loading experiments from {csv_file}: {e}")

def create_average_curve(experiments, time_col='x', intensity_col='y', experiment_indices=None):
    """
    Create average FRAP curve from selected experiments
    Handles experiments with different time points by interpolating to common grid
    """
    if experiment_indices is None:
        experiment_indices = list(range(len(experiments)))
    
    # Collect all unique time points and determine common time grid
    all_times = []
    for idx in experiment_indices:
        exp_data = experiments[idx]
        times = exp_data[time_col].values
        times = times[~np.isnan(times)]  # Remove NaN times
        all_times.extend(times)
    
    if not all_times:
        raise ValueError("No valid time data found in selected experiments")
    
    # Create common time grid (use union of all time points)
    unique_times = np.sort(np.unique(all_times))
    
    # Interpolate all experiments to common time grid
    interpolated_curves = []
    for idx in experiment_indices:
        exp_data = experiments[idx]
        
        # Get valid data points (no NaN in time or intensity)
        valid_mask = (~np.isnan(exp_data[time_col].values)) & (~np.isnan(exp_data[intensity_col].values))
        
        if np.sum(valid_mask) < 2:  # Need at least 2 points for interpolation
            print(f"Warning: Experiment {idx} has insufficient data points, skipping...")
            continue
        
        time_vals = exp_data[time_col].values[valid_mask]
        intensity_vals = exp_data[intensity_col].values[valid_mask]
        
        # Interpolate to common time grid
        # Only interpolate within the range of available data
        min_time, max_time = np.min(time_vals), np.max(time_vals)
        interpolation_mask = (unique_times >= min_time) & (unique_times <= max_time)
        
        if np.sum(interpolation_mask) < 2:
            print(f"Warning: Experiment {idx} time range too limited, skipping...")
            continue
        
        # Perform interpolation
        interpolated_intensity = np.full(len(unique_times), np.nan)
        try:
            interpolated_intensity[interpolation_mask] = np.interp(
                unique_times[interpolation_mask], time_vals, intensity_vals
            )
            interpolated_curves.append(interpolated_intensity)
        except Exception as e:
            print(f"Warning: Failed to interpolate experiment {idx}: {e}")
            continue
    
    if not interpolated_curves:
        raise ValueError("No valid intensity data found in selected experiments after interpolation")
    
    # Calculate average intensity at each time point
    intensity_array = np.array(interpolated_curves)
    average_intensity = np.nanmean(intensity_array, axis=0)
    
    # Remove time points where average is NaN (no data from any experiment)
    valid_mask = ~np.isnan(average_intensity)
    time_points = unique_times[valid_mask]
    average_intensity = average_intensity[valid_mask]
    
    print(f"Created average curve with {len(time_points)} time points from {len(interpolated_curves)} experiments")
    
    return time_points, average_intensity, interpolated_curves

def triple_exponential(x, A0, a0, A1, a1, A2, a2):
    """
    Triple exponential FRAP recovery model
    y = 1 + A0*exp(-a0*x) + A1*exp(-a1*x) + A2*exp(-a2*x)
    """
    return 1 + A0 * np.exp(-a0 * x) + A1 * np.exp(-a1 * x) + A2 * np.exp(-a2 * x)

def calculate_aic_bic(y_observed, y_predicted, n_params):
    """
    Calculate Akaike Information Criterion (AIC) and Bayesian Information Criterion (BIC)
    
    Parameters:
    - y_observed: observed data points
    - y_predicted: fitted/predicted data points
    - n_params: number of parameters in the model
    
    Returns:
    - aic: Akaike Information Criterion
    - bic: Bayesian Information Criterion
    - log_likelihood: log-likelihood of the model
    """
    n = len(y_observed)
    
    # Calculate residual sum of squares
    rss = np.sum((y_observed - y_predicted) ** 2)
    
    # Calculate log-likelihood assuming normal distribution of errors
    # L = (1/sqrt(2π*σ²))^n * exp(-RSS/(2σ²))
    # where σ² = RSS/n (maximum likelihood estimator)
    sigma_squared = rss / n
    
    if sigma_squared <= 0:
        # Handle edge case where fit is perfect
        log_likelihood = np.inf
        aic = -np.inf
        bic = -np.inf
    else:
        log_likelihood = -n/2 * (np.log(2 * np.pi * sigma_squared) + 1)
        
        # AIC = 2k - 2ln(L) where k is number of parameters
        aic = 2 * n_params - 2 * log_likelihood
        
        # BIC = ln(n)k - 2ln(L) where n is number of data points
        bic = np.log(n) * n_params - 2 * log_likelihood
    
    return aic, bic, log_likelihood

def calculate_dual_aic_bic(y_data_combined, y_pred_combined, n_params, split_idx):
    """
    Calculate AIC/BIC for dual dataset fitting
    
    Parameters:
    - y_data_combined: combined observed data from both datasets
    - y_pred_combined: combined predicted data from both datasets  
    - n_params: total number of parameters in the model
    - split_idx: index where dataset 1 ends and dataset 2 begins
    
    Returns:
    - overall_aic, overall_bic: information criteria for combined fit
    - aic_1, bic_1: information criteria for dataset 1 only
    - aic_2, bic_2: information criteria for dataset 2 only
    """
    # Overall (combined) AIC/BIC
    overall_aic, overall_bic, overall_ll = calculate_aic_bic(y_data_combined, y_pred_combined, n_params)
    
    # Individual dataset AIC/BIC (for comparison)
    y_data_1 = y_data_combined[:split_idx]
    y_pred_1 = y_pred_combined[:split_idx]
    y_data_2 = y_data_combined[split_idx:]
    y_pred_2 = y_pred_combined[split_idx:]
    
    aic_1, bic_1, ll_1 = calculate_aic_bic(y_data_1, y_pred_1, n_params)
    aic_2, bic_2, ll_2 = calculate_aic_bic(y_data_2, y_pred_2, n_params)
    
    return {
        'overall_aic': overall_aic,
        'overall_bic': overall_bic,
        'overall_log_likelihood': overall_ll,
        'aic_1': aic_1,
        'bic_1': bic_1,
        'log_likelihood_1': ll_1,
        'aic_2': aic_2,
        'bic_2': bic_2,
        'log_likelihood_2': ll_2
    }

def dual_triple_exponential_shared_component(x_data_list, params, shared_component_idx):
    """
    Dual dataset fitting with one shared rate parameter
    
    Parameters:
    - x_data_list: [x1, x2] time arrays for dataset 1 and 2
    - params: parameter array that varies based on which component is shared
    - shared_component_idx: which component is shared (0=fast, 1=medium, 2=slow)
    
    Returns: concatenated y values for both datasets
    """
    x1, x2 = x_data_list
    
    if shared_component_idx == 0:  # Share fast component (a0)
        # params: [A0_1, shared_a0, A1_1, a1_1, A2_1, a2_1, A0_2, A1_2, a1_2, A2_2, a2_2]
        A0_1, shared_a0, A1_1, a1_1, A2_1, a2_1 = params[:6]
        A0_2, A1_2, a1_2, A2_2, a2_2 = params[6:]
        
        y1 = 1 + A0_1 * np.exp(-shared_a0 * x1) + A1_1 * np.exp(-a1_1 * x1) + A2_1 * np.exp(-a2_1 * x1)
        y2 = 1 + A0_2 * np.exp(-shared_a0 * x2) + A1_2 * np.exp(-a1_2 * x2) + A2_2 * np.exp(-a2_2 * x2)
        
    elif shared_component_idx == 1:  # Share medium component (a1)
        # params: [A0_1, a0_1, A1_1, shared_a1, A2_1, a2_1, A0_2, a0_2, A1_2, A2_2, a2_2]
        A0_1, a0_1, A1_1, shared_a1, A2_1, a2_1 = params[:6]
        A0_2, a0_2, A1_2, A2_2, a2_2 = params[6:]
        
        y1 = 1 + A0_1 * np.exp(-a0_1 * x1) + A1_1 * np.exp(-shared_a1 * x1) + A2_1 * np.exp(-a2_1 * x1)
        y2 = 1 + A0_2 * np.exp(-a0_2 * x2) + A1_2 * np.exp(-shared_a1 * x2) + A2_2 * np.exp(-a2_2 * x2)
        
    else:  # shared_component_idx == 2, Share slow component (a2)
        # params: [A0_1, a0_1, A1_1, a1_1, A2_1, shared_a2, A0_2, a0_2, A1_2, a1_1, A2_2]
        A0_1, a0_1, A1_1, a1_1, A2_1, shared_a2 = params[:6]
        A0_2, a0_2, A1_2, a1_1, A2_2 = params[6:]
        
        y1 = 1 + A0_1 * np.exp(-a0_1 * x1) + A1_1 * np.exp(-a1_1 * x1) + A2_1 * np.exp(-shared_a2 * x1)
        y2 = 1 + A0_2 * np.exp(-a0_2 * x2) + A1_2 * np.exp(-a1_1 * x2) + A2_2 * np.exp(-shared_a2 * x2)
    
    return np.concatenate([y1, y2])

def dual_triple_exponential_shared_component_with_fixed_rates(x_data_list, params, shared_component_idx, fixed_rates):
    """
    Dual dataset fitting with one shared rate parameter and optional fixed fast rates
    
    Parameters:
    - x_data_list: [x1, x2] time arrays for dataset 1 and 2
    - params: parameter array that varies based on which component is shared and what's fixed
    - shared_component_idx: which component is shared (0=fast, 1=medium, 2=slow)
    - fixed_rates: dict with 'dataset_1' and 'dataset_2' fast rates (None if free)
    
    Returns: concatenated y values for both datasets
    """
    x1, x2 = x_data_list
    
    # Determine if fast rates are fixed
    a0_1_fixed = fixed_rates['dataset_1'] is not None
    a0_2_fixed = fixed_rates['dataset_2'] is not None
    
    if shared_component_idx == 0:  # Share fast component (a0) - incompatible with fixed fast rates
        if a0_1_fixed or a0_2_fixed:
            raise ValueError("Cannot share fast component when fast rates are fixed!")
        
        # params: [A0_1, shared_a0, A1_1, a1_1, A2_1, a2_1, A0_2, A1_2, a1_2, A2_2, a2_2]
        A0_1, shared_a0, A1_1, a1_1, A2_1, a2_1 = params[:6]
        A0_2, A1_2, a1_2, A2_2, a2_2 = params[6:]
        
        y1 = 1 + A0_1 * np.exp(-shared_a0 * x1) + A1_1 * np.exp(-a1_1 * x1) + A2_1 * np.exp(-a2_1 * x1)
        y2 = 1 + A0_2 * np.exp(-shared_a0 * x2) + A1_2 * np.exp(-a1_2 * x2) + A2_2 * np.exp(-a2_2 * x2)
        
    elif shared_component_idx == 1:  # Share medium component (a1)
        if a0_1_fixed and a0_2_fixed:
            # params: [A0_1, A1_1, shared_a1, A2_1, a2_1, A0_2, A1_2, A2_2, a2_2]
            A0_1, A1_1, shared_a1, A2_1, a2_1 = params[:5]
            A0_2, A1_2, A2_2, a2_2 = params[5:]
            a0_1, a0_2 = fixed_rates['dataset_1'], fixed_rates['dataset_2']
            
        elif a0_1_fixed and not a0_2_fixed:
            # params: [A0_1, A1_1, shared_a1, A2_1, a2_1, A0_2, a0_2, A1_2, A2_2, a2_2]
            A0_1, A1_1, shared_a1, A2_1, a2_1 = params[:5]
            A0_2, a0_2, A1_2, A2_2, a2_2 = params[5:]
            a0_1 = fixed_rates['dataset_1']
            
        elif not a0_1_fixed and a0_2_fixed:
            # params: [A0_1, a0_1, A1_1, shared_a1, A2_1, a2_1, A0_2, A1_2, A2_2, a2_2]
            A0_1, a0_1, A1_1, shared_a1, A2_1, a2_1 = params[:6]
            A0_2, A1_2, A2_2, a2_2 = params[6:]
            a0_2 = fixed_rates['dataset_2']
            
        else:  # Both free
            # params: [A0_1, a0_1, A1_1, shared_a1, A2_1, a2_1, A0_2, a0_2, A1_2, A2_2, a2_2]
            A0_1, a0_1, A1_1, shared_a1, A2_1, a2_1 = params[:6]
            A0_2, a0_2, A1_2, A2_2, a2_2 = params[6:]
        
        y1 = 1 + A0_1 * np.exp(-a0_1 * x1) + A1_1 * np.exp(-shared_a1 * x1) + A2_1 * np.exp(-a2_1 * x1)
        y2 = 1 + A0_2 * np.exp(-a0_2 * x2) + A1_2 * np.exp(-shared_a1 * x2) + A2_2 * np.exp(-a2_2 * x2)
        
    else:  # shared_component_idx == 2, Share slow component (a2)
        if a0_1_fixed and a0_2_fixed:
            # params: [A0_1, A1_1, a1_1, A2_1, shared_a2, A0_2, A1_2, a1_2, A2_2]
            A0_1, A1_1, a1_1, A2_1, shared_a2 = params[:5]
            A0_2, A1_2, a1_2, A2_2 = params[5:]
            a0_1, a0_2 = fixed_rates['dataset_1'], fixed_rates['dataset_2']
            
        elif a0_1_fixed and not a0_2_fixed:
            # params: [A0_1, A1_1, a1_1, A2_1, shared_a2, A0_2, a0_2, A1_2, a1_2, A2_2]
            A0_1, A1_1, a1_1, A2_1, shared_a2 = params[:5]
            A0_2, a0_2, A1_2, a1_2, A2_2 = params[5:]
            a0_1 = fixed_rates['dataset_1']
            
        elif not a0_1_fixed and a0_2_fixed:
            # params: [A0_1, a0_1, A1_1, a1_1, A2_1, shared_a2, A0_2, A1_2, a1_2, A2_2]
            A0_1, a0_1, A1_1, a1_1, A2_1, shared_a2 = params[:6]
            A0_2, A1_2, a1_2, A2_2 = params[6:]
            a0_2 = fixed_rates['dataset_2']
            
        else:  # Both free
            # params: [A0_1, a0_1, A1_1, a1_1, A2_1, shared_a2, A0_2, a0_2, A1_2, a1_2, A2_2]
            A0_1, a0_1, A1_1, a1_1, A2_1, shared_a2 = params[:6]
            A0_2, a0_2, A1_2, a1_2, A2_2 = params[6:]
        
        y1 = 1 + A0_1 * np.exp(-a0_1 * x1) + A1_1 * np.exp(-a1_1 * x1) + A2_1 * np.exp(-shared_a2 * x1)
        y2 = 1 + A0_2 * np.exp(-a0_2 * x2) + A1_2 * np.exp(-a1_2 * x2) + A2_2 * np.exp(-shared_a2 * x2)
    
    return np.concatenate([y1, y2])

def setup_parameters_and_bounds_with_fixed_rates(shared_component_idx, fixed_rates):
    """Setup parameter names and bounds based on shared component and fixed fast rates"""
    
    max_half_life_hours = 5
    max_half_life_seconds = max_half_life_hours * 3600
    min_slow_rate = np.log(2) / max_half_life_seconds
    
    # Determine which fast rates are fixed
    a0_1_fixed = fixed_rates['dataset_1'] is not None
    a0_2_fixed = fixed_rates['dataset_2'] is not None
    
    # Check compatibility
    if shared_component_idx == 0 and (a0_1_fixed or a0_2_fixed):
        raise ValueError("Cannot share fast component when fast rates are fixed!")
    
    if shared_component_idx == 1:  # Share medium component (a1)
        if a0_1_fixed and a0_2_fixed:
            param_names = ['A0_1', 'A1_1', 'shared_medium_rate', 'A2_1', 'a2_1',
                          'A0_2', 'A1_2', 'A2_2', 'a2_2']
            p0 = [-0.8, -0.15, 0.01, -0.05, 0.001,    # Dataset 1
                  -0.8, -0.15, -0.05, 0.001]           # Dataset 2
            lower_bounds = [-2, -2, 0, -2, min_slow_rate,    # Dataset 1
                           -2, -2, -2, min_slow_rate]         # Dataset 2
            upper_bounds = [0, 0, 10, 0, 10,                 # Dataset 1
                           0, 0, 0, 10]                      # Dataset 2
            shared_rate_idx = 2
            
        elif a0_1_fixed and not a0_2_fixed:
            param_names = ['A0_1', 'A1_1', 'shared_medium_rate', 'A2_1', 'a2_1',
                          'A0_2', 'a0_2', 'A1_2', 'A2_2', 'a2_2']
            p0 = [-0.8, -0.15, 0.01, -0.05, 0.001,    # Dataset 1
                  -0.8, 0.1, -0.15, -0.05, 0.001]     # Dataset 2
            lower_bounds = [-2, -2, 0, -2, min_slow_rate,    # Dataset 1
                           -2, 0, -2, -2, min_slow_rate]      # Dataset 2
            upper_bounds = [0, 0, 10, 0, 10,                 # Dataset 1
                           0, 10, 0, 0, 10]                  # Dataset 2
            shared_rate_idx = 2
            
        elif not a0_1_fixed and a0_2_fixed:
            param_names = ['A0_1', 'a0_1', 'A1_1', 'shared_medium_rate', 'A2_1', 'a2_1',
                          'A0_2', 'A1_2', 'A2_2', 'a2_2']
            p0 = [-0.8, 0.1, -0.15, 0.01, -0.05, 0.001,  # Dataset 1
                  -0.8, -0.15, -0.05, 0.001]              # Dataset 2
            lower_bounds = [-2, 0, -2, 0, -2, min_slow_rate,    # Dataset 1
                           -2, -2, -2, min_slow_rate]            # Dataset 2
            upper_bounds = [0, 10, 0, 10, 0, 10,                # Dataset 1
                           0, 0, 0, 10]                         # Dataset 2
            shared_rate_idx = 3
            
        else:  # Both free
            param_names = ['A0_1', 'a0_1', 'A1_1', 'shared_medium_rate', 'A2_1', 'a2_1',
                          'A0_2', 'a0_2', 'A1_2', 'A2_2', 'a2_2']
            p0 = [-0.8, 0.1, -0.15, 0.01, -0.05, 0.001,  # Dataset 1
                  -0.8, 0.1, -0.15, -0.05, 0.001]        # Dataset 2
            lower_bounds = [-2, 0, -2, 0, -2, min_slow_rate,    # Dataset 1
                           -2, 0, -2, -2, min_slow_rate]         # Dataset 2
            upper_bounds = [0, 10, 0, 10, 0, 10,                # Dataset 1
                           0, 10, 0, 0, 10]                     # Dataset 2
            shared_rate_idx = 3
            
    elif shared_component_idx == 2:  # Share slow component (a2)
        if a0_1_fixed and a0_2_fixed:
            param_names = ['A0_1', 'A1_1', 'a1_1', 'A2_1', 'shared_slow_rate',
                          'A0_2', 'A1_2', 'a1_2', 'A2_2']
            p0 = [-0.8, -0.15, 0.01, -0.05, 0.001,    # Dataset 1
                  -0.8, -0.15, 0.01, -0.05]           # Dataset 2
            lower_bounds = [-2, -2, 0, -2, min_slow_rate,    # Dataset 1
                           -2, -2, 0, -2]                    # Dataset 2
            upper_bounds = [0, 0, 10, 0, 10,                 # Dataset 1
                           0, 0, 10, 0]                     # Dataset 2
            shared_rate_idx = 4
            
        elif a0_1_fixed and not a0_2_fixed:
            param_names = ['A0_1', 'A1_1', 'a1_1', 'A2_1', 'shared_slow_rate',
                          'A0_2', 'a0_2', 'A1_2', 'a1_2', 'A2_2']
            p0 = [-0.8, -0.15, 0.01, -0.05, 0.001,    # Dataset 1
                  -0.8, 0.1, -0.15, 0.01, -0.05]      # Dataset 2
            lower_bounds = [-2, -2, 0, -2, min_slow_rate,    # Dataset 1
                           -2, 0, -2, 0, -2]                 # Dataset 2
            upper_bounds = [0, 0, 10, 0, 10,                 # Dataset 1
                           0, 10, 0, 10, 0]                 # Dataset 2
            shared_rate_idx = 4
            
        elif not a0_1_fixed and a0_2_fixed:
            param_names = ['A0_1', 'a0_1', 'A1_1', 'a1_1', 'A2_1', 'shared_slow_rate',
                          'A0_2', 'A1_2', 'a1_2', 'A2_2']
            p0 = [-0.8, 0.1, -0.15, 0.01, -0.05, 0.001,  # Dataset 1
                  -0.8, -0.15, 0.01, -0.05]               # Dataset 2
            lower_bounds = [-2, 0, -2, 0, -2, min_slow_rate,    # Dataset 1
                           -2, -2, 0, -2]                       # Dataset 2
            upper_bounds = [0, 10, 0, 10, 0, 10,                # Dataset 1
                           0, 0, 10, 0]                         # Dataset 2
            shared_rate_idx = 5
            
        else:  # Both free
            param_names = ['A0_1', 'a0_1', 'A1_1', 'a1_1', 'A2_1', 'shared_slow_rate',
                          'A0_2', 'a0_2', 'A1_2', 'a1_2', 'A2_2']
            p0 = [-0.8, 0.1, -0.15, 0.01, -0.05, 0.001,  # Dataset 1
                  -0.8, 0.1, -0.15, 0.01, -0.05]          # Dataset 2
            lower_bounds = [-2, 0, -2, 0, -2, min_slow_rate,    # Dataset 1
                           -2, 0, -2, 0, -2]                    # Dataset 2
            upper_bounds = [0, 10, 0, 10, 0, 10,                # Dataset 1
                           0, 10, 0, 10, 0]                     # Dataset 2
            shared_rate_idx = 5
            
    else:  # shared_component_idx == 0, Share fast component
        if a0_1_fixed or a0_2_fixed:
            raise ValueError("Cannot share fast component when fast rates are fixed!")
        
        param_names = ['A0_1', 'shared_fast_rate', 'A1_1', 'a1_1', 'A2_1', 'a2_1',
                      'A0_2', 'A1_2', 'a1_2', 'A2_2', 'a2_2']
        p0 = [-0.8, 0.1, -0.15, 0.01, -0.05, 0.001,  # Dataset 1
              -0.8, -0.15, 0.01, -0.05, 0.001]        # Dataset 2
        lower_bounds = [-2, 0, -2, 0, -2, min_slow_rate,  # Dataset 1
                       -2, -2, 0, -2, min_slow_rate]        # Dataset 2
        upper_bounds = [0, 10, 0, 10, 0, 10,              # Dataset 1
                       0, 0, 10, 0, 10]                    # Dataset 2
        shared_rate_idx = 1
    
    bounds = (lower_bounds, upper_bounds)
    
    # Add fixed rates information to parameter names for clarity
    fixed_info = []
    if fixed_rates['dataset_1'] is not None:
        fixed_info.append(f"a0_1_FIXED_{fixed_rates['dataset_1']:.3f}")
    if fixed_rates['dataset_2'] is not None:
        fixed_info.append(f"a0_2_FIXED_{fixed_rates['dataset_2']:.3f}")
    
    return param_names, p0, bounds, shared_rate_idx, fixed_info

def extract_rates_for_half_lives_with_fixed(params, param_names, shared_component_idx, fixed_rates):
    """Extract rate parameters for half-life calculations including fixed rates"""
    
    # Determine which fast rates are fixed
    a0_1_fixed = fixed_rates['dataset_1'] is not None
    a0_2_fixed = fixed_rates['dataset_2'] is not None
    
    if shared_component_idx == 1:  # Share medium component (a1)
        if a0_1_fixed and a0_2_fixed:
            # No a0 in params, shared_a1 at index 2, a2_1 at 4, a2_2 at 8
            shared_rate = params[2]
            rates1 = [fixed_rates['dataset_1'], shared_rate, params[4]]
            rates2 = [fixed_rates['dataset_2'], shared_rate, params[8]]
            
        elif a0_1_fixed and not a0_2_fixed:
            # a0_2 at index 6, shared_a1 at 2, a2_1 at 4, a2_2 at 9
            shared_rate = params[2]
            rates1 = [fixed_rates['dataset_1'], shared_rate, params[4]]
            rates2 = [params[6], shared_rate, params[9]]
            
        elif not a0_1_fixed and a0_2_fixed:
            # a0_1 at index 1, shared_a1 at 3, a2_1 at 5, a2_2 at 9
            shared_rate = params[3]
            rates1 = [params[1], shared_rate, params[5]]
            rates2 = [fixed_rates['dataset_2'], shared_rate, params[9]]
            
        else:  # Both free
            # a0_1 at index 1, shared_a1 at 3, a2_1 at 5, a0_2 at 7, a2_2 at 10
            shared_rate = params[3]
            rates1 = [params[1], shared_rate, params[5]]
            rates2 = [params[7], shared_rate, params[10]]
            
    elif shared_component_idx == 2:  # Share slow component (a2)
        if a0_1_fixed and a0_2_fixed:
            # No a0 in params, a1_1 at 2, shared_a2 at 4, a1_2 at 7
            shared_rate = params[4]
            rates1 = [fixed_rates['dataset_1'], params[2], shared_rate]
            rates2 = [fixed_rates['dataset_2'], params[7], shared_rate]
            
        elif a0_1_fixed and not a0_2_fixed:
            # a0_2 at 6, a1_1 at 2, shared_a2 at 4, a1_2 at 8
            shared_rate = params[4]
            rates1 = [fixed_rates['dataset_1'], params[2], shared_rate]
            rates2 = [params[6], params[8], shared_rate]
            
        elif not a0_1_fixed and a0_2_fixed:
            # a0_1 at 1, a1_1 at 3, shared_a2 at 5, a1_2 at 8
            shared_rate = params[5]
            rates1 = [params[1], params[3], shared_rate]
            rates2 = [fixed_rates['dataset_2'], params[8], shared_rate]
            
        else:  # Both free
            # a0_1 at 1, a1_1 at 3, shared_a2 at 5, a0_2 at 7, a1_2 at 9
            shared_rate = params[5]
            rates1 = [params[1], params[3], shared_rate]
            rates2 = [params[7], params[9], shared_rate]
            
    else:  # shared_component_idx == 0, Share fast component
        if a0_1_fixed or a0_2_fixed:
            raise ValueError("Cannot share fast component when fast rates are fixed!")
        
        # shared_a0 at 1, a1_1 at 3, a2_1 at 5, a1_2 at 8, a2_2 at 10
        shared_rate = params[1]
        rates1 = [shared_rate, params[3], params[5]]
        rates2 = [shared_rate, params[8], params[10]]
    
    return rates1, rates2, shared_rate

def dual_bootstrap_frap_fitting(datasets, shared_component, fixed_rates, n_bootstrap=500, random_seed=42):
    """
    Bootstrap analysis for dual FRAP datasets with one shared rate component and optional fixed fast rates
    """
    
    np.random.seed(random_seed)
    
    exp1 = datasets['dataset_1']['experiments']
    exp2 = datasets['dataset_2']['experiments']
    n_exp1, n_exp2 = len(exp1), len(exp2)
    
    shared_name, shared_component_idx = shared_component
    
    print(f"\n" + "="*70)
    print("DUAL BOOTSTRAP ANALYSIS WITH FAST RATE OPTIONS")
    print("="*70)
    print(f"Dataset 1: {datasets['dataset_1']['name']} ({n_exp1} experiments)")
    print(f"Dataset 2: {datasets['dataset_2']['name']} ({n_exp2} experiments)")
    print(f"Shared component: {shared_name} (component index {shared_component_idx})")
    
    # Display fast rate settings
    if fixed_rates['dataset_1'] is not None:
        print(f"Dataset 1 fast rate: FIXED at {fixed_rates['dataset_1']:.6f} s⁻¹")
    else:
        print(f"Dataset 1 fast rate: FREE (fitted)")
    
    if fixed_rates['dataset_2'] is not None:
        print(f"Dataset 2 fast rate: FIXED at {fixed_rates['dataset_2']:.6f} s⁻¹")
    else:
        print(f"Dataset 2 fast rate: FREE (fitted)")
    
    print(f"Bootstrap iterations: {n_bootstrap}")
    print(f"Random seed: {random_seed}")
    
    # Setup parameters based on shared component and fixed rates
    try:
        param_names, p0, bounds, shared_rate_idx, fixed_info = setup_parameters_and_bounds_with_fixed_rates(shared_component_idx, fixed_rates)
    except ValueError as e:
        print(f"Error: {e}")
        return None, None, datasets
    
    max_half_life_hours = 5
    max_half_life_seconds = max_half_life_hours * 3600
    min_slow_rate = np.log(2) / max_half_life_seconds
    
    print(f"\nConstraints:")
    print(f"  Maximum slow component half-life: {max_half_life_hours} hours")
    print(f"  Minimum slow rate: {min_slow_rate:.2e} s⁻¹")
    print(f"  Parameter structure: {len(param_names)} parameters")
    print(f"  Shared parameter: {param_names[shared_rate_idx]} at index {shared_rate_idx}")
    if fixed_info:
        print(f"  Fixed parameters: {', '.join(fixed_info)}")
    
    # Fit original averaged data
    print("\nFitting original averaged data...")
    try:
        time1, intensity1, _ = create_average_curve(exp1)
        time2, intensity2, _ = create_average_curve(exp2)
        
        # Prepare data for fitting
        x_data_list = [time1, time2]
        y_data_combined = np.concatenate([intensity1, intensity2])
        
        # Define fitting wrapper
        def fit_wrapper(x_dummy, *params):
            return dual_triple_exponential_shared_component_with_fixed_rates(x_data_list, params, shared_component_idx, fixed_rates)
        
        # Fit combined data
        popt_orig, pcov_orig = curve_fit(
            fit_wrapper, 
            np.arange(len(y_data_combined)),  # Dummy x values
            y_data_combined,
            p0=p0,
            bounds=bounds,
            maxfev=50000
        )
        
        # Calculate R-squared for each dataset
        y_pred_combined = dual_triple_exponential_shared_component_with_fixed_rates(x_data_list, popt_orig, shared_component_idx, fixed_rates)
        y_pred1 = y_pred_combined[:len(intensity1)]
        y_pred2 = y_pred_combined[len(intensity1):]
        
        # R-squared for dataset 1
        ss_res1 = np.sum((intensity1 - y_pred1) ** 2)
        ss_tot1 = np.sum((intensity1 - np.mean(intensity1)) ** 2)
        r_squared1 = 1 - (ss_res1 / ss_tot1)
        
        # R-squared for dataset 2
        ss_res2 = np.sum((intensity2 - y_pred2) ** 2)
        ss_tot2 = np.sum((intensity2 - np.mean(intensity2)) ** 2)
        r_squared2 = 1 - (ss_res2 / ss_tot2)
        
        # Calculate AIC and BIC
        n_params = len(popt_orig)
        aic_bic_results = calculate_dual_aic_bic(
            y_data_combined, y_pred_combined, n_params, len(intensity1)
        )
        
        print(f"Original fit successful:")
        print(f"  Dataset 1 R² = {r_squared1:.6f}")
        print(f"  Dataset 2 R² = {r_squared2:.6f}")
        print(f"  Shared {shared_name} rate: {popt_orig[shared_rate_idx]:.6f} s⁻¹")
        print(f"  Overall AIC = {aic_bic_results['overall_aic']:.2f}")
        print(f"  Overall BIC = {aic_bic_results['overall_bic']:.2f}")
        print(f"  Number of parameters: {n_params}")
        
        original_fit = {
            'params': popt_orig,
            'param_names': param_names,
            'covariance': pcov_orig,
            'r_squared_1': r_squared1,
            'r_squared_2': r_squared2,
            'time_1': time1, 'intensity_1': intensity1, 'fitted_1': y_pred1,
            'time_2': time2, 'intensity_2': intensity2, 'fitted_2': y_pred2,
            'shared_component': shared_name,
            'shared_component_idx': shared_component_idx,
            'shared_rate': popt_orig[shared_rate_idx],
            'shared_rate_idx': shared_rate_idx,
            'fixed_rates': fixed_rates,
            'fixed_info': fixed_info,
            'aic_bic': aic_bic_results,
            'n_params': n_params
        }
        
    except Exception as e:
        print(f"Original fit failed: {e}")
        original_fit = None
    
    # Bootstrap iterations
    print(f"\nPerforming {n_bootstrap} bootstrap iterations...")
    bootstrap_results = []
    successful_fits = 0
    
    for i in range(n_bootstrap):
        if (i + 1) % 100 == 0:
            print(f"  Completed {i + 1}/{n_bootstrap} iterations...")
        
        try:
            # Resample experiments for both datasets
            resampled_idx1 = np.random.choice(n_exp1, size=n_exp1, replace=True)
            resampled_idx2 = np.random.choice(n_exp2, size=n_exp2, replace=True)
            
            # Create average curves from resampled experiments
            time1_boot, intensity1_boot, _ = create_average_curve(exp1, experiment_indices=resampled_idx1)
            time2_boot, intensity2_boot, _ = create_average_curve(exp2, experiment_indices=resampled_idx2)
            
            # Prepare bootstrap data for fitting
            x_data_boot = [time1_boot, time2_boot]
            y_data_boot = np.concatenate([intensity1_boot, intensity2_boot])
            
            # Define fitting wrapper for bootstrap
            def fit_wrapper_boot(x_dummy, *params):
                return dual_triple_exponential_shared_component_with_fixed_rates(x_data_boot, params, shared_component_idx, fixed_rates)
            
            # Fit bootstrap data
            popt_boot, pcov_boot = curve_fit(
                fit_wrapper_boot,
                np.arange(len(y_data_boot)),
                y_data_boot,
                p0=p0,
                bounds=bounds,
                maxfev=50000
            )
            
            # Calculate R-squared for bootstrap fit
            y_pred_boot = dual_triple_exponential_shared_component_with_fixed_rates(x_data_boot, popt_boot, shared_component_idx, fixed_rates)
            y_pred1_boot = y_pred_boot[:len(intensity1_boot)]
            y_pred2_boot = y_pred_boot[len(intensity1_boot):]
            
            r_squared1_boot = 1 - (np.sum((intensity1_boot - y_pred1_boot) ** 2) / 
                                   np.sum((intensity1_boot - np.mean(intensity1_boot)) ** 2))
            r_squared2_boot = 1 - (np.sum((intensity2_boot - y_pred2_boot) ** 2) / 
                                   np.sum((intensity2_boot - np.mean(intensity2_boot)) ** 2))
            
            # Calculate AIC and BIC for bootstrap fit
            n_params_boot = len(popt_boot)
            aic_bic_boot = calculate_dual_aic_bic(
                y_data_boot, y_pred_boot, n_params_boot, len(intensity1_boot)
            )
            
            # Calculate parameter errors
            param_errors = np.sqrt(np.diag(pcov_boot))
            
            # Calculate half-lives for each dataset
            rates1, rates2, shared_rate = extract_rates_for_half_lives_with_fixed(popt_boot, param_names, shared_component_idx, fixed_rates)
            
            half_lives1 = [np.log(2) / rate if rate > 0 else np.inf for rate in rates1]
            half_lives2 = [np.log(2) / rate if rate > 0 else np.inf for rate in rates2]
            
            # Store results
            result = {
                'iteration': i + 1,
                'resampled_exp1': list(resampled_idx1),
                'resampled_exp2': list(resampled_idx2),
                'fit_success': True
            }
            
            # Add all parameters
            for j, (param_name, param_val, param_err) in enumerate(zip(param_names, popt_boot, param_errors)):
                result[param_name] = param_val
                result[f'{param_name}_error'] = param_err
            
            # Add fixed rate information
            if fixed_rates['dataset_1'] is not None:
                result['a0_1_fixed'] = fixed_rates['dataset_1']
            if fixed_rates['dataset_2'] is not None:
                result['a0_2_fixed'] = fixed_rates['dataset_2']
            
            # Add R-squared values
            result['r_squared_1'] = r_squared1_boot
            result['r_squared_2'] = r_squared2_boot
            
            # Add AIC/BIC values
            result['overall_aic'] = aic_bic_boot['overall_aic']
            result['overall_bic'] = aic_bic_boot['overall_bic']
            result['overall_log_likelihood'] = aic_bic_boot['overall_log_likelihood']
            result['aic_1'] = aic_bic_boot['aic_1']
            result['bic_1'] = aic_bic_boot['bic_1']
            result['log_likelihood_1'] = aic_bic_boot['log_likelihood_1']
            result['aic_2'] = aic_bic_boot['aic_2']
            result['bic_2'] = aic_bic_boot['bic_2']
            result['log_likelihood_2'] = aic_bic_boot['log_likelihood_2']
            result['n_params'] = n_params_boot
            
            # Add half-lives
            result['t_half_fast_1'] = half_lives1[0]
            result['t_half_medium_1'] = half_lives1[1] 
            result['t_half_slow_1'] = half_lives1[2]
            result['t_half_fast_2'] = half_lives2[0]
            result['t_half_medium_2'] = half_lives2[1]
            result['t_half_slow_2'] = half_lives2[2]
            
            bootstrap_results.append(result)
            successful_fits += 1
            
        except Exception as e:
            # Record failed fit
            result = {
                'iteration': i + 1,
                'resampled_exp1': list(resampled_idx1) if 'resampled_idx1' in locals() else [],
                'resampled_exp2': list(resampled_idx2) if 'resampled_idx2' in locals() else [],
                'fit_success': False,
                'error_message': str(e)
            }
            
            # Add NaN values for all parameters
            for param_name in param_names:
                result[param_name] = np.nan
                result[f'{param_name}_error'] = np.nan
            
            # Add fixed rate information
            if fixed_rates['dataset_1'] is not None:
                result['a0_1_fixed'] = fixed_rates['dataset_1']
            if fixed_rates['dataset_2'] is not None:
                result['a0_2_fixed'] = fixed_rates['dataset_2']
            
            result['r_squared_1'] = np.nan
            result['r_squared_2'] = np.nan
            
            for dataset in ['1', '2']:
                for comp in ['fast', 'medium', 'slow']:
                    result[f't_half_{comp}_{dataset}'] = np.nan
            
            # Add NaN AIC/BIC values for failed fits
            aic_bic_params = ['overall_aic', 'overall_bic', 'overall_log_likelihood',
                             'aic_1', 'bic_1', 'log_likelihood_1',
                             'aic_2', 'bic_2', 'log_likelihood_2', 'n_params']
            for param in aic_bic_params:
                result[param] = np.nan
            
            bootstrap_results.append(result)
    
    print(f"\nBootstrap completed:")
    print(f"  Successful fits: {successful_fits}/{n_bootstrap} ({100*successful_fits/n_bootstrap:.1f}%)")
    print(f"  Failed fits: {n_bootstrap - successful_fits}/{n_bootstrap}")
    
    # Convert to DataFrame
    bootstrap_df = pd.DataFrame(bootstrap_results)
    
    return bootstrap_df, original_fit, datasets

def analyze_dual_bootstrap_results(bootstrap_df, original_fit, datasets, output_prefix):
    """Analyze dual bootstrap results and generate summary statistics"""
    
    # Filter successful fits only
    successful_df = bootstrap_df[bootstrap_df['fit_success'] == True].copy()
    n_successful = len(successful_df)
    
    if n_successful == 0:
        print("No successful fits to analyze!")
        return None
    
    print(f"\nAnalyzing {n_successful} successful bootstrap fits...")
    
    # Get parameter names and shared component info
    shared_component = original_fit['shared_component']
    shared_component_idx = original_fit['shared_component_idx']
    param_names = original_fit['param_names']
    fixed_rates = original_fit['fixed_rates']
    
    print(f"\nDUAL DATASET BOOTSTRAP RESULTS:")
    print(f"Dataset 1: {datasets['dataset_1']['name']}")
    print(f"Dataset 2: {datasets['dataset_2']['name']}")
    print(f"Shared component: {shared_component}")
    
    # Display fixed rate info
    if fixed_rates['dataset_1'] is not None:
        print(f"Dataset 1 fast rate: FIXED at {fixed_rates['dataset_1']:.6f} s⁻¹")
    if fixed_rates['dataset_2'] is not None:
        print(f"Dataset 2 fast rate: FIXED at {fixed_rates['dataset_2']:.6f} s⁻¹")
    
    print(f"{'='*80}")
    print(f"{'Parameter':<25} {'Mean':<12} {'Std Dev':<12} {'95% CI Lower':<12} {'95% CI Upper':<12}")
    print(f"{'-'*80}")
    
    summary_stats = {}
    
    # Analyze each parameter
    for param in param_names + ['r_squared_1', 'r_squared_2'] + ['overall_aic', 'overall_bic', 'aic_1', 'bic_1', 'aic_2', 'bic_2']:
        if param in successful_df.columns:
            values = successful_df[param].values
            values = values[np.isfinite(values)]  # Remove inf/nan
            
            if len(values) > 0:
                mean_val = np.mean(values)
                std_val = np.std(values)
                ci_lower = np.percentile(values, 2.5)
                ci_upper = np.percentile(values, 97.5)
                
                summary_stats[param] = {
                    'mean': mean_val, 'std': std_val,
                    'ci_lower': ci_lower, 'ci_upper': ci_upper,
                    'values': values
                }
                
                # Special formatting for different parameter types
                if 'shared' in param:
                    print(f"{param:<25} {mean_val:<12.6f} {std_val:<12.6f} {ci_lower:<12.6f} {ci_upper:<12.6f} *SHARED*")
                elif 'aic' in param or 'bic' in param:
                    print(f"{param:<25} {mean_val:<12.2f} {std_val:<12.2f} {ci_lower:<12.2f} {ci_upper:<12.2f}")
                else:
                    print(f"{param:<25} {mean_val:<12.6f} {std_val:<12.6f} {ci_lower:<12.6f} {ci_upper:<12.6f}")
    
    # Analyze half-lives
    print(f"\nHALF-LIFE ANALYSIS:")
    print(f"{'='*80}")
    print(f"{'Half-life':<25} {'Mean (s)':<12} {'Std Dev':<12} {'95% CI Lower':<12} {'95% CI Upper':<12}")
    print(f"{'-'*80}")
    
    half_life_params = []
    for dataset in ['1', '2']:
        for comp in ['fast', 'medium', 'slow']:
            half_life_params.append(f't_half_{comp}_{dataset}')
    
    for param in half_life_params:
        if param in successful_df.columns:
            values = successful_df[param].values
            values = values[np.isfinite(values)]  # Remove inf/nan
            
            if len(values) > 0:
                mean_val = np.mean(values)
                std_val = np.std(values)
                ci_lower = np.percentile(values, 2.5)
                ci_upper = np.percentile(values, 97.5)
                
                summary_stats[param] = {
                    'mean': mean_val, 'std': std_val,
                    'ci_lower': ci_lower, 'ci_upper': ci_upper,
                    'values': values
                }
                
                # Mark shared component half-lives
                is_shared = False
                if shared_component_idx == 0 and 'fast' in param:
                    is_shared = True
                elif shared_component_idx == 1 and 'medium' in param:
                    is_shared = True
                elif shared_component_idx == 2 and 'slow' in param:
                    is_shared = True
                
                # Mark fixed fast rates
                is_fixed = False
                if 'fast' in param:
                    if param.endswith('_1') and fixed_rates['dataset_1'] is not None:
                        is_fixed = True
                    elif param.endswith('_2') and fixed_rates['dataset_2'] is not None:
                        is_fixed = True
                
                marker = ""
                if is_shared:
                    marker += " *SHARED*"
                if is_fixed:
                    marker += " *FIXED*"
                
                print(f"{param:<25} {mean_val:<12.1f} {std_val:<12.1f} {ci_lower:<12.1f} {ci_upper:<12.1f}{marker}")
    
    # Save results
    bootstrap_file = f"{output_prefix}_dual_bootstrap_results.csv"
    bootstrap_df.to_csv(bootstrap_file, index=False)
    print(f"\nBootstrap results saved to: {bootstrap_file}")

    # Save summary statistics
    summary_file = f"{output_prefix}_dual_summary_statistics.txt"
    with open(summary_file, 'w') as f:
        f.write("Dual FRAP Bootstrap Analysis Summary\n")
        f.write("="*50 + "\n\n")
        
        f.write(f"Dataset 1: {datasets['dataset_1']['name']}\n")
        f.write(f"Dataset 2: {datasets['dataset_2']['name']}\n")
        f.write(f"Shared component: {shared_component}\n")
        
        if fixed_rates['dataset_1'] is not None:
            f.write(f"Dataset 1 fast rate: FIXED at {fixed_rates['dataset_1']:.6f} s⁻¹\n")
        if fixed_rates['dataset_2'] is not None:
            f.write(f"Dataset 2 fast rate: FIXED at {fixed_rates['dataset_2']:.6f} s⁻¹\n")
        
        f.write(f"\nBootstrap iterations: {len(bootstrap_df)}\n")
        f.write(f"Successful fits: {n_successful} ({100*n_successful/len(bootstrap_df):.1f}%)\n\n")
        
        f.write("PARAMETER ESTIMATES (Mean ± Standard Deviation):\n")
        f.write("-"*50 + "\n")
        
        for param in param_names:
            if param in summary_stats:
                stats = summary_stats[param]
                marker = " *SHARED*" if 'shared' in param else ""
                f.write(f"{param:<25}: {stats['mean']:>8.6f} ± {stats['std']:>8.6f}{marker}\n")
        
        f.write("\nR-SQUARED VALUES:\n")
        f.write("-"*20 + "\n")
        for dataset in ['1', '2']:
            param = f'r_squared_{dataset}'
            if param in summary_stats:
                stats = summary_stats[param]
                f.write(f"Dataset {dataset} R²{'':<15}: {stats['mean']:>8.6f} ± {stats['std']:>8.6f}\n")
        
        f.write("\nHALF-LIVES (seconds):\n")
        f.write("-"*25 + "\n")
        for param in half_life_params:
            if param in summary_stats:
                stats = summary_stats[param]
                is_shared = False
                if shared_component_idx == 0 and 'fast' in param:
                    is_shared = True
                elif shared_component_idx == 1 and 'medium' in param:
                    is_shared = True
                elif shared_component_idx == 2 and 'slow' in param:
                    is_shared = True
                
                is_fixed = False
                if 'fast' in param:
                    if param.endswith('_1') and fixed_rates['dataset_1'] is not None:
                        is_fixed = True
                    elif param.endswith('_2') and fixed_rates['dataset_2'] is not None:
                        is_fixed = True
                
                marker = ""
                if is_shared:
                    marker += " *SHARED*"
                if is_fixed:
                    marker += " *FIXED*"
                
                f.write(f"{param:<25}: {stats['mean']:>8.1f} ± {stats['std']:>8.1f}{marker}\n")
        
        # Add AIC/BIC section
        f.write("\nINFORMATION CRITERIA:\n")
        f.write("-"*25 + "\n")
        
        # Overall fit information criteria
        if 'overall_aic' in summary_stats:
            stats_aic = summary_stats['overall_aic']
            f.write(f"Overall AIC{'':<15}: {stats_aic['mean']:>8.2f} ± {stats_aic['std']:>8.2f}\n")
        
        if 'overall_bic' in summary_stats:
            stats_bic = summary_stats['overall_bic']
            f.write(f"Overall BIC{'':<15}: {stats_bic['mean']:>8.2f} ± {stats_bic['std']:>8.2f}\n")
        
        # Individual dataset information criteria
        for dataset in ['1', '2']:
            for criterion in ['aic', 'bic']:
                param = f'{criterion}_{dataset}'
                if param in summary_stats:
                    stats = summary_stats[param]
                    f.write(f"Dataset {dataset} {criterion.upper()}{'':<12}: {stats['mean']:>8.2f} ± {stats['std']:>8.2f}\n")
        
        # Original fit information criteria
        if original_fit and 'aic_bic' in original_fit:
            aic_bic_orig = original_fit['aic_bic']
            f.write(f"\nORIGINAL FIT INFORMATION CRITERIA:\n")
            f.write("-"*35 + "\n")
            f.write(f"Overall AIC: {aic_bic_orig['overall_aic']:.2f}\n")
            f.write(f"Overall BIC: {aic_bic_orig['overall_bic']:.2f}\n")
            f.write(f"Dataset 1 AIC: {aic_bic_orig['aic_1']:.2f}\n")
            f.write(f"Dataset 1 BIC: {aic_bic_orig['bic_1']:.2f}\n")
            f.write(f"Dataset 2 AIC: {aic_bic_orig['aic_2']:.2f}\n")
            f.write(f"Dataset 2 BIC: {aic_bic_orig['bic_2']:.2f}\n")
            f.write(f"Number of parameters: {original_fit['n_params']}\n")
    
    print(f"Summary statistics saved to: {summary_file}")
    
    return summary_stats

def load_dual_datasets():
    """Interactive selection and loading of two CSV files"""
    
    print("\n" + "="*60)
    print("DUAL DATASET SELECTION")
    print("="*60)
    
    datasets = {}
    for i in [1, 2]:
        print(f"\nSELECTING DATASET {i}:")
        print("-" * 30)
        
        # Get CSV file
        csv_file = get_csv_file_selection(f"Dataset {i}")
        
        # Preview and confirm
        if not preview_csv_file(csv_file):
            print(f"Please select a different file for Dataset {i}.")
            continue
        
        # Load experiments
        try:
            experiments = load_multiple_experiments(csv_file)
            datasets[f'dataset_{i}'] = {
                'file': csv_file,
                'experiments': experiments,
                'name': os.path.splitext(os.path.basename(csv_file))[0]
            }
            print(f"✓ Dataset {i}: Loaded {len(experiments)} experiments from {os.path.basename(csv_file)}")
        except Exception as e:
            print(f"✗ Error loading Dataset {i}: {e}")
            return None
    
    return datasets

def get_shared_component_choice():
    """Get user choice for which component to share between datasets"""
    
    print("\n" + "="*60)
    print("SHARED COMPONENT SELECTION")
    print("="*60)
    print("Which exponential component should have the SAME rate between the two datasets?")
    print("1. Fast component (a0) - typically bleaching/diffusion")
    print("2. Medium component (a1) - typically chromatin exchange") 
    print("3. Slow component (a2) - typically stable binding")
    print()
    
    while True:
        choice = input("Choose component to share (1, 2, or 3): ").strip()
        
        if choice == "1":
            return 'fast', 0
        elif choice == "2":
            return 'medium', 1
        elif choice == "3":
            return 'slow', 2
        else:
            print("Invalid choice! Please enter 1, 2, or 3.")

def get_fast_rate_options(datasets):
    """Get user choice for fast rate handling for each dataset"""
    
    print("\n" + "="*60)
    print("FAST COMPONENT RATE OPTIONS")
    print("="*60)
    print("How would you like to handle the fast component (a0) rates?")
    print("1. Fit freely for both datasets (default)")
    print("2. Fix fast rate for Dataset 1 only")
    print("3. Fix fast rate for Dataset 2 only") 
    print("4. Fix fast rates for both datasets (different values)")
    print("5. Fix fast rates for both datasets (same value)")
    print()
    
    while True:
        choice = input("Choose option (1-5): ").strip()
        
        if choice == "1":
            return {'dataset_1': None, 'dataset_2': None}
        
        elif choice == "2":
            rate1 = get_fast_rate_input("Dataset 1")
            return {'dataset_1': rate1, 'dataset_2': None}
        
        elif choice == "3":
            rate2 = get_fast_rate_input("Dataset 2")
            return {'dataset_1': None, 'dataset_2': rate2}
        
        elif choice == "4":
            rate1 = get_fast_rate_input("Dataset 1")
            rate2 = get_fast_rate_input("Dataset 2")
            return {'dataset_1': rate1, 'dataset_2': rate2}
        
        elif choice == "5":
            rate = get_fast_rate_input("Both datasets")
            return {'dataset_1': rate, 'dataset_2': rate}
        
        else:
            print("Invalid choice! Please enter 1, 2, 3, 4, or 5.")

def get_fast_rate_input(dataset_label):
    """Get fast rate value from user"""
    
    print(f"\nSetting fast rate for {dataset_label}:")
    print("The fast component typically represents bleaching/diffusion (range: 0.01-10 s⁻¹)")
    
    while True:
        try:
            rate_input = input(f"Enter fast rate (a0) in s⁻¹ for {dataset_label}: ").strip()
            rate = float(rate_input)
            
            if rate <= 0:
                print("Fast rate must be positive!")
                continue
            elif rate > 50:
                confirm = input(f"Warning: {rate} s⁻¹ is very high. Continue? (y/n): ")
                if confirm.lower() not in ['y', 'yes']:
                    continue
            
            print(f"✓ Fast rate for {dataset_label}: {rate:.6f} s⁻¹")
            return rate
            
        except ValueError:
            print("Invalid input! Please enter a number.")

if __name__ == "__main__":
    print("=== DUAL FRAP BOOTSTRAP ANALYSIS WITH FAST RATE OPTIONS ===")
    
    # Step 1: Load dual datasets
    datasets = load_dual_datasets()
    if datasets is None:
        print("Failed to load datasets. Exiting.")
        exit(1)
    
    # Step 2: Choose shared component
    shared_component = get_shared_component_choice()
    
    # Step 3: Choose fast rate options
    fixed_rates = get_fast_rate_options(datasets)
    
    # Step 4: Run dual bootstrap analysis
    bootstrap_df, original_fit, datasets = dual_bootstrap_frap_fitting(
        datasets=datasets,
        shared_component=shared_component,
        fixed_rates=fixed_rates,
        n_bootstrap=500,
        random_seed=42
    )
    
    if bootstrap_df is None:
        print("Bootstrap analysis failed. Exiting.")
        exit(1)
    
    # Step 5: Analyze results
    fast_rate_suffix = ""
    if fixed_rates['dataset_1'] is not None and fixed_rates['dataset_2'] is not None:
        if fixed_rates['dataset_1'] == fixed_rates['dataset_2']:
            fast_rate_suffix = f"_fixed_a0_{fixed_rates['dataset_1']:.3f}"
        else:
            fast_rate_suffix = f"_fixed_a0_1_{fixed_rates['dataset_1']:.3f}_a0_2_{fixed_rates['dataset_2']:.3f}"
    elif fixed_rates['dataset_1'] is not None:
        fast_rate_suffix = f"_fixed_a0_1_{fixed_rates['dataset_1']:.3f}"
    elif fixed_rates['dataset_2'] is not None:
        fast_rate_suffix = f"_fixed_a0_2_{fixed_rates['dataset_2']:.3f}"
    
    output_prefix = f"{datasets['dataset_1']['name']}_vs_{datasets['dataset_2']['name']}_shared_{shared_component[0]}{fast_rate_suffix}"
    
    summary_stats = analyze_dual_bootstrap_results(bootstrap_df, original_fit, datasets, output_prefix)
    
    print(f"\n" + "="*70)
    print("ANALYSIS COMPLETED")
    print("="*70)
    print(f"Output files saved with prefix: {output_prefix}")
    print(f"✓ Bootstrap results: {output_prefix}_dual_bootstrap_results.csv")
    print(f"✓ Summary statistics: {output_prefix}_dual_summary_statistics.txt")