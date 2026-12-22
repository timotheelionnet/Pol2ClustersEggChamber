import pandas as pd
import numpy as np
import glob
import os
from tkinter import filedialog
import tkinter as tk

def select_directory():
    """Open a dialog to select input directory"""
    root = tk.Tk()
    root.withdraw()  # Hide the main window
    directory = filedialog.askdirectory(title="Select parent directory containing subfolders with CSV files")
    root.destroy()
    return directory

def process_single_folder(folder_path):
    """Process FRAP data in a single folder"""
    print(f"\n{'='*60}")
    print(f"Processing folder: {os.path.basename(folder_path)}")
    print(f"{'='*60}")
    
    # Change to the folder
    original_dir = os.getcwd()
    os.chdir(folder_path)
    
    try:
        # Find files with the specified patterns
        all_file = glob.glob("*-all.csv")
        bg_file = glob.glob("*-bg.csv")
        r1_file = glob.glob("*-R1.csv")
        r2_file = glob.glob("*-R2.csv")
        
        if not all([all_file, bg_file, r1_file, r2_file]):
            print("Error: Could not find all required files (*-all.csv, *-bg.csv, *-R1.csv, *-R2.csv)")
            print(f"Found files: {glob.glob('*.csv')}")
            return None
        
        # Read the CSV files
        try:
            df_all = pd.read_csv(all_file[0])
            df_bg = pd.read_csv(bg_file[0])
            df_r1 = pd.read_csv(r1_file[0])
            df_r2 = pd.read_csv(r2_file[0])
            
            print(f"Loaded files:")
            print(f"  - {all_file[0]}")
            print(f"  - {bg_file[0]}")
            print(f"  - {r1_file[0]}")
            print(f"  - {r2_file[0]}")
            
        except Exception as e:
            print(f"Error reading files: {e}")
            return None
        
        # Find 'mean' columns (case-insensitive)
        def find_mean_column(df, filename):
            mean_cols = [col for col in df.columns if 'mean' in col.lower()]
            if not mean_cols:
                print(f"Warning: No 'mean' column found in {filename}")
                print(f"Available columns: {list(df.columns)}")
                return None
            if len(mean_cols) > 1:
                print(f"Warning: Multiple 'mean' columns found in {filename}: {mean_cols}")
                print(f"Using: {mean_cols[0]}")
            return mean_cols[0]
        
        # Extract mean columns
        mean_col_all = find_mean_column(df_all, all_file[0])
        mean_col_bg = find_mean_column(df_bg, bg_file[0])
        mean_col_r1 = find_mean_column(df_r1, r1_file[0])
        mean_col_r2 = find_mean_column(df_r2, r2_file[0])
        
        if None in [mean_col_all, mean_col_bg, mean_col_r1, mean_col_r2]:
            print("Error: Could not find mean columns in all files")
            return None
        
        # Extract the mean data
        mean_all = df_all[mean_col_all].values
        mean_bg = df_bg[mean_col_bg].values
        mean_r1 = df_r1[mean_col_r1].values
        mean_r2 = df_r2[mean_col_r2].values
        
        # Calculate ratios: (R1-bg)/(all-bg) and (R2-bg)/(all-bg)
        denominator = mean_all - mean_bg
        
        # Handle division by zero
        denominator = np.where(denominator == 0, np.nan, denominator)
        
        ratio_r1 = (mean_r1 - mean_bg) / denominator
        ratio_r2 = (mean_r2 - mean_bg) / denominator
        
        # Second normalization: make average of first 4 rows equal to 1
        def normalize_to_first_four(data):
            """Normalize data so that the mean of first 4 values equals 1"""
            if len(data) < 4:
                print(f"Warning: Less than 4 data points available for normalization")
                return data
            
            first_four_mean = np.nanmean(data[:4])
            if first_four_mean == 0 or np.isnan(first_four_mean):
                print("Warning: Cannot normalize - first 4 values average to 0 or NaN")
                return data
            
            return data / first_four_mean
        
        ratio_r1_norm = normalize_to_first_four(ratio_r1)
        ratio_r2_norm = normalize_to_first_four(ratio_r2)
        
        print(f"\nFirst 4 values normalization:")
        print(f"R1 - Original first 4 mean: {np.nanmean(ratio_r1[:4]):.4f}, After norm: {np.nanmean(ratio_r1_norm[:4]):.4f}")
        print(f"R2 - Original first 4 mean: {np.nanmean(ratio_r2[:4]):.4f}, After norm: {np.nanmean(ratio_r2_norm[:4]):.4f}")
        
        # Create results dataframe
        results_df = pd.DataFrame({
            'all_mean': mean_all,
            'bg_mean': mean_bg,
            'r1_mean': mean_r1,
            'r2_mean': mean_r2,
            'ratio_r1_normalized': ratio_r1,
            'ratio_r2_normalized': ratio_r2,
            'ratio_r1_norm_first4': ratio_r1_norm,
            'ratio_r2_norm_first4': ratio_r2_norm
        })
        
        # Save results in the current folder
        folder_name = os.path.basename(folder_path)
        output_filename = f"frap_ratios_results_{folder_name}.csv"
        results_df.to_csv(output_filename, index=False)
        
        print(f"\nCalculations completed!")
        print(f"Results saved to: {output_filename}")
        print(f"Summary statistics (after second normalization):")
        print(f"R1 ratio - Mean: {np.nanmean(ratio_r1_norm):.4f}, Std: {np.nanstd(ratio_r1_norm):.4f}")
        print(f"R2 ratio - Mean: {np.nanmean(ratio_r2_norm):.4f}, Std: {np.nanstd(ratio_r2_norm):.4f}")
        
        return results_df, folder_name
        
    finally:
        # Always return to original directory
        os.chdir(original_dir)

def process_frap_data():
    # Select parent directory
    parent_dir = select_directory()
    if not parent_dir:
        print("No directory selected. Exiting...")
        return
    
    print(f"Selected parent directory: {parent_dir}")
    
    # Find all subdirectories
    subdirs = [d for d in os.listdir(parent_dir) 
               if os.path.isdir(os.path.join(parent_dir, d)) and not d.startswith('.')]
    
    if not subdirs:
        print("No subdirectories found in the selected directory.")
        return
    
    print(f"\nFound {len(subdirs)} subdirectories:")
    for subdir in subdirs:
        print(f"  - {subdir}")
    
    # Process each subdirectory
    all_results = {}
    successful_folders = []
    failed_folders = []
    
    for subdir in subdirs:
        folder_path = os.path.join(parent_dir, subdir)
        try:
            result = process_single_folder(folder_path)
            if result is not None:
                results_df, folder_name = result
                all_results[folder_name] = results_df
                successful_folders.append(folder_name)
            else:
                failed_folders.append(subdir)
        except Exception as e:
            print(f"\nError processing folder {subdir}: {e}")
            failed_folders.append(subdir)
    
    # Create summary report
    print(f"\n{'='*60}")
    print("PROCESSING SUMMARY")
    print(f"{'='*60}")
    print(f"Total folders found: {len(subdirs)}")
    print(f"Successfully processed: {len(successful_folders)}")
    print(f"Failed: {len(failed_folders)}")
    
    if successful_folders:
        print(f"\nSuccessful folders:")
        for folder in successful_folders:
            print(f"  ✓ {folder}")
    
    if failed_folders:
        print(f"\nFailed folders:")
        for folder in failed_folders:
            print(f"  ✗ {folder}")
    
    # Create combined results file
    if all_results:
        os.chdir(parent_dir)
        
        # Create a summary DataFrame with key metrics from each folder
        summary_data = []
        for folder_name, df in all_results.items():
            summary_data.append({
                'folder': folder_name,
                'r1_mean': np.nanmean(df['ratio_r1_norm_first4']),
                'r1_std': np.nanstd(df['ratio_r1_norm_first4']),
                'r2_mean': np.nanmean(df['ratio_r2_norm_first4']),
                'r2_std': np.nanstd(df['ratio_r2_norm_first4']),
                'data_points': len(df)
            })
        
        summary_df = pd.DataFrame(summary_data)
        summary_df.to_csv("frap_analysis_summary.csv", index=False)
        print(f"\nCombined summary saved to: frap_analysis_summary.csv")
        
        # Create combined tables for G and S subfolders
        g_folders = {k: v for k, v in all_results.items() if '-G' in k}
        s_folders = {k: v for k, v in all_results.items() if '-S' in k}
        
        def create_combined_table(folders_dict, ratio_column, suffix):
            """Create a combined table with specified ratio column from folders"""
            if not folders_dict:
                print(f"No folders found for {suffix}")
                return
            
            combined_data = {}
            max_length = 0
            
            # Collect all data and find maximum length
            for folder_name, df in folders_dict.items():
                data = df[ratio_column].values
                combined_data[folder_name] = data
                max_length = max(max_length, len(data))
            
            # Create DataFrame with equal length columns (pad with NaN if needed)
            combined_df_data = {}
            for folder_name, data in combined_data.items():
                if len(data) < max_length:
                    padded_data = np.pad(data.astype(float), (0, max_length - len(data)), 
                                       mode='constant', constant_values=np.nan)
                else:
                    padded_data = data
                combined_df_data[folder_name] = padded_data
            
            combined_df = pd.DataFrame(combined_df_data)
            filename = f"combined_{ratio_column}_{suffix}.csv"
            combined_df.to_csv(filename, index=False)
            print(f"Combined {ratio_column} for {suffix} folders saved to: {filename}")
            
            return combined_df
        
        # Generate the 4 combined tables
        print(f"\nGenerating combined ratio tables...")
        print(f"Found {len(g_folders)} G-folders and {len(s_folders)} S-folders")
        
        if g_folders:
            print(f"G-folders: {list(g_folders.keys())}")
            create_combined_table(g_folders, 'ratio_r1_norm_first4', 'G')
            create_combined_table(g_folders, 'ratio_r2_norm_first4', 'G')
        
        if s_folders:
            print(f"S-folders: {list(s_folders.keys())}")
            create_combined_table(s_folders, 'ratio_r1_norm_first4', 'S')
            create_combined_table(s_folders, 'ratio_r2_norm_first4', 'S')
        
        if not g_folders and not s_folders:
            print("Warning: No folders with '-G' or '-S' in their names were found")
    
    return all_results

if __name__ == "__main__":
    results = process_frap_data()