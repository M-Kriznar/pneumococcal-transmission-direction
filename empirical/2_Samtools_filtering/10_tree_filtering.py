import os
import argparse
import shutil
import pandas as pd
from collections import Counter

def auto_detect_samples(stats_df):
    """Identify the two most frequent host.id values"""
    host_counts = Counter(stats_df['host.id'])
    return [host for host, _ in host_counts.most_common(2)]

def filter_and_copy_trees(input_folder, output_folder):
    # Create output folders
    os.makedirs(output_folder, exist_ok=True)
    os.makedirs(os.path.join(output_folder, 'RAxMLfiles'), exist_ok=True)
    
    # Read stats file with robust parsing
    stats_file = os.path.join(input_folder, 'myoutput_patStats.csv')
    stats_df = pd.read_csv(stats_file, encoding='utf-8-sig')
    
    # Auto-detect the two sample IDs
    sample1, sample2 = auto_detect_samples(stats_df)
    print(f"Detected samples: {sample1} and {sample2}")
    
    # Filter to only include these samples
    stats_df = stats_df[stats_df['host.id'].isin([sample1, sample2])]
    
    # Get unique tree IDs containing both samples
    tree_counts = stats_df.groupby('tree.id')['host.id'].nunique()
    valid_trees = tree_counts[tree_counts == 2].index.tolist()
    print(f"Found {len(valid_trees)} trees containing both samples")
    
    # File processing functions
    def get_window_id(filename):
        parts = filename.split('_')
        for i in range(len(parts)-2):
            if parts[i+1] == 'to' and parts[i].isdigit() and parts[i+2].split('.')[0].isdigit():
                return f"{parts[i]}_to_{parts[i+2].split('.')[0]}"
        return None
    
    # Copy matching files
    for filename in os.listdir(input_folder):
        if filename == 'myoutput_patStats.csv':
            continue
            
        window_id = get_window_id(filename)
        if window_id and window_id in valid_trees:
            shutil.copy2(
                os.path.join(input_folder, filename),
                os.path.join(output_folder, filename)
            )
    
    # Copy RAxML files
    raxml_dir = os.path.join(input_folder, 'RAxMLfiles')
    if os.path.exists(raxml_dir):
        for raxml_file in os.listdir(raxml_dir):
            window_id = get_window_id(raxml_file)
            if window_id and window_id in valid_trees:
                shutil.copy2(
                    os.path.join(raxml_dir, raxml_file),
                    os.path.join(output_folder, 'RAxMLfiles', raxml_file)
                )

if __name__ == "__main__":
    parser = argparse.ArgumentParser(description="Copy trees containing both samples")
    parser.add_argument("input_folder")
    parser.add_argument("output_folder", nargs="?", help="Default: INPUT/filteredTrees")
    args = parser.parse_args()
    filter_and_copy_trees(args.input_folder, args.output_folder or os.path.join(args.input_folder, "filteredTrees"))
