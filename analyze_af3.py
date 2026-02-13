#!/usr/bin/env python



# Import libraries:

import os
import json
import numpy as np
import pandas as pd
import string
import seaborn as sns
import matplotlib.pyplot as plt
from ipywidgets import interact, widgets



# Function to load JSON data from a file

def extract_data(json_file_path):
    try:
        # Open the JSON file and load the data
        with open(json_file_path, 'r') as file:
            data = json.load(file)
        return data

    except Exception as e:
        print("Error reading the JSON file:", e)


# Function to convert a number to Excel-style column label

def number_to_column_label(num):
    letters = ''
    while num > 0:
        num, remainder = divmod(num - 1, 26)
        letters = chr(65 + remainder) + letters
    return letters


# Function to load JSON data from a file

def extract_data(json_file_path):
    try:
        # Open the JSON file and load the data
        with open(json_file_path, 'r') as file:
            data = json.load(file)
        return data

    except Exception as e:
        print("Error reading the JSON file:", e)


# Function to display plot based on selected chain

def display_plot(selected_chain):

    chain_df = subdfs[selected_chain]
    chain_df['x'] = chain_df.index.astype(int)  # Convert index to integer

    # Set the maximum number of x-axis ticks based on the length of the chain data
    max_ticks = 20  # Set a maximum number of ticks
    interval = max(1, len(chain_df) // max_ticks)  # Calculate the interval

    # Set x-axis ticks to integers with a fixed interval
    x_ticks = np.arange(np.ceil(chain_df['x'].min()), chain_df['x'].max() + 1, step=interval)

    plt.figure(figsize=(18, 10))
    new_plot = sns.lineplot(data=chain_df, x='x', y='atom_plddts', color='k')

    plt.xticks(x_ticks)  # Set the x-axis ticks
    plt.title(f'Entity {selected_chain} pLDDTs per atom')
    plt.xlabel('Atom id')
    plt.ylabel('Atom pLDDT')

    return plt


# Function to load JSON data from a file

def extract_data(json_file_path):
    try:
        # Open the JSON file and load the data
        with open(json_file_path, 'r') as file:
            data = json.load(file)
        return data

    except Exception as e:
        print("Error reading the JSON file:", e)


# Function to calculate chain lengths

def calculate_chain_lengths(token_res_ids):
    chain_lengths = []
    current_chain_length = 1  # Initialize with 1 to account for the first residue
    previous_residue = token_res_ids[0]

    for residue in token_res_ids[1:]:
        if residue == previous_residue + 1:
            current_chain_length += 1
        else:
            chain_lengths.append(current_chain_length)
            current_chain_length = 1
        previous_residue = residue

    # Add length of the last chain
    chain_lengths.append(current_chain_length)

    return chain_lengths


# Function to load JSON data from a file

def extract_data(json_file_path):
    try:
        # Open the JSON file and load the data
        with open(json_file_path, 'r') as file:
            data = json.load(file)
        return data

    except Exception as e:
        print("Error reading the JSON file:", e)


# Function to calculate chain lengths

def calculate_chain_lengths(token_res_ids):
    chain_lengths = []
    current_chain_length = 1  # Initialize with 1 to account for the first residue
    previous_residue = token_res_ids[0]

    for residue in token_res_ids[1:]:
        if residue == previous_residue + 1:
            current_chain_length += 1
        else:
            chain_lengths.append(current_chain_length)
            current_chain_length = 1
        previous_residue = residue

    # Add length of the last chain
    chain_lengths.append(current_chain_length)

    return chain_lengths



# Define directory to store outputs:

output_folder="analysis"
folder_prefix = output_folder.split('/')[-1]

os.makedirs(output_folder, exist_ok=True)



# Define variables for running the script:

model = "fold_OTUD7B_1_49_Ub2"

model_list = ['0', '1', '2', '3', '4']



for model_num in model_list:


    print("Model " + model_num)
    

    # Define output directory:
    
    output_folder_model = os.path.join(output_folder, "Model_" + model_num)
    os.makedirs(output_folder_model, exist_ok=True)


    # Define ending for filenames:
    
    selected_integer_ending = model_num


    # Define data file paths:
    
    selected_full_data_file_path = model + "_full_data_" + model_num + ".json"
    selected_summary_confidences_file_path = model + "_summary_confidences_" + model_num + ".json"
    selected_model_file_path = model + "_model_" + model_num + ".cif"


    #### Create global confidence measures and ipTM matrix ####


    # Load data:
    
    data = extract_data(selected_summary_confidences_file_path)
    chain_iptm = data['chain_iptm']
    chain_pair_iptm = data['chain_pair_iptm']
    fraction_disordered = data['fraction_disordered']
    has_clash = data['has_clash']
    iptm = data['iptm']
    num_recycles = data['num_recycles']
    ptm = data['ptm']
    ranking_score = data['ranking_score']
    chain_ptm = data['chain_ptm']


    # Dump the statistics:
    
    print(selected_summary_confidences_file_path)
    print()
    print('fraction_disordered: {}'.format(fraction_disordered))
    print('has_clash: {}'.format(has_clash))
    print('iptm: {}'.format(iptm))
    print('num_recycles: {}'.format(num_recycles))
    print('ptm: {}'.format(ptm))
    print('ranking_score: {}'.format(ranking_score))


    # Display more rows and columns:
    
    pd.set_option('display.max_rows', 100)
    pd.set_option('display.max_columns', 100)


    # Create DataFrame for chain_ipTM and chain_ptm:
    
    df = pd.DataFrame({'chain_ptm': chain_ptm, 'chain_iptm': chain_iptm})


    # Convert numerical index to letters (A-Z, then AA, AB, ...):
    
    df.index = [number_to_column_label(i) for i in range(1, len(df.index) + 1)]

 
    # Create DataFrame for ipTM matrix:
    
    df = pd.DataFrame(chain_pair_iptm)


    # Convert numerical index to letters (A-Z, then AA, AB, ...):
    
    df.index = [number_to_column_label(i) for i in range(1, len(df.index) + 1)]


    # Convert numerical column headers to letters (A-Z, then AA, AB, ...):
    
    df.columns = [number_to_column_label(i) for i in range(1, len(df.columns) + 1)]

 
    # Visualize as heatmap plot:
    
    plt.figure(figsize=(12, 8))
    iptm_matrix_heatmap = sns.heatmap(df, cmap='coolwarm')


    # Adjust y-axis ticks to ensure all letters are displayed:
    
    plt.yticks(np.arange(0.5, len(df.index), 1), df.index, rotation=0)

    plt.title('ipTM Matrix Heatmap')
    plt.xlabel('Entity id')
    plt.ylabel('Entity id')

    iptm_matrix_heatmap_image = iptm_matrix_heatmap.get_figure()


    # Store which folder was used when creating the figure:
    
    iptm_matrix_heatmap_folder = output_folder



    #### pLDDTs for all atoms in a specified entity #### 


    # Put the data into arrays:
    
    data = extract_data(selected_full_data_file_path)
    atom_chain_ids = data['atom_chain_ids']
    atom_plddts = data['atom_plddts']
    token_res_ids = data['token_res_ids']

    unique_chains = list(set(atom_chain_ids))


    # Create DataFrame:
    
    df = pd.DataFrame({'atom_chain_ids': atom_chain_ids, 'atom_plddts': atom_plddts})


    # Group the DataFrame by the 'atom_chain_ids' column into chains:
    
    grouped = df.groupby('atom_chain_ids')


    # Iterate over the chains and create sub-DataFrames:
    
    subdfs = {}
    for i, (chain, chain_df) in enumerate(grouped):
        # Convert numerical index to Excel-style column label
        letters = ''
        j = i
        while j >= 0:
            letters = chr(65 + j % 26) + letters
            j = j // 26 - 1
        subdfs[letters] = chain_df


    # Sort the keys of subdfs so that A to Z shows first:
    
    sorted_keys = sorted(subdfs.keys(), key=lambda x: (len(x), x))


    # Dropdown widget:
    
    chain_selector = widgets.Dropdown(
        options=sorted_keys,
        value=sorted_keys[0],
        description='Select Entity:',
        disabled=False,
    )


    for unique_chain in unique_chains:
    
        new_plot = display_plot(selected_chain=unique_chain)
    
        output_folder_plddt=os.path.join(output_folder_model, "plDDT")

        os.makedirs(output_folder_plddt, exist_ok=True)

        path = os.path.join(output_folder_plddt, folder_prefix + "_pLDDT_Model_" + selected_integer_ending +  "_Chain_" + unique_chain + ".png")
        new_plot.savefig(path)

    plt.close()


    #### Predicted Alignment Error (PAE) Heatmap ####


    # Put the data into arrays:
    
    data = extract_data(selected_full_data_file_path)
    pae_data = data['pae']
    token_res_ids = data['token_res_ids']


    # Calculate entity lengths:
    
    chain_lengths = calculate_chain_lengths(token_res_ids)


    # Calculate total number of residues:
    
    total_residues = sum(chain_lengths)


    # Create heatmap:
    
    plt.figure(figsize=(8, 6))


    # Plot the heatmap for the entire data:
    
    pae_heatmap = sns.heatmap(pae_data, cmap='viridis', cbar_kws={'label': 'Expected Position Error (Ångströms)'}, square=True)


    # Customize plot:
    
    plt.title('Predicted Alignment Error (PAE) Heatmap')
    #plt.xlabel('Scored residue')
    plt.xlabel('')
    #plt.ylabel('Aligned residue')
    plt.ylabel('')

    # Set tick positions to cover the full range of data:
    
    tick_positions = np.arange(total_residues)
    tick_labels = [str(i+1) for i in range(total_residues)]  # Adjust for 1-based indexing


    # Adjust tick frequency:
    
    num_ticks = 10  # Change this value to adjust the number of ticks
    tick_step = total_residues // num_ticks
    if tick_step == 0:  # Ensure at least one tick per interval
        tick_step = 1
    #plt.xticks(tick_positions[::tick_step], tick_labels[::tick_step], rotation=45)
    #plt.xticks(tick_positions[::tick_step], "", rotation=45)
    plt.xticks([], "", rotation=45)
    #plt.yticks(tick_positions[::tick_step], tick_labels[::tick_step])
    #plt.yticks(tick_positions[::tick_step], "")
    plt.yticks([], "")

    # Show color legend:
    
    cbar = pae_heatmap.collections[0].colorbar
    cbar.set_label('Expected Position Error (Ångströms)')


    pae_heatmap_image = pae_heatmap.get_figure()


    # Store which folder was used when creating the figure:
    
    pae_heatmap_folder = output_folder



    #### Contact Probability Heatmap ####


    # Put the data into arrays:
    
    data = extract_data(selected_full_data_file_path)
    contact_data = data['contact_probs']
    token_res_ids = data['token_res_ids']


    # Calculate chain lengths:
    
    chain_lengths = calculate_chain_lengths(token_res_ids)


    # Calculate total number of residues:
    
    total_residues = sum(chain_lengths)


    # Create heatmap:
    
    plt.figure(figsize=(8, 6))


    # Plot the heatmap for the entire data:
    
    contact_probs_heatmap = sns.heatmap(contact_data, cmap='viridis', cbar_kws={'label': 'PAE'}, square=True)


    # Customize plot:
    
    plt.title('Contact Probability Heatmap')
    plt.xlabel('Residue id')
    plt.ylabel('Residue id')


    # Set tick positions to cover the full range of data:
    
    tick_positions = np.arange(total_residues)
    tick_labels = [str(i+1) for i in range(total_residues)]  # Adjust for 1-based indexing


    # Adjust tick frequency:
    
    num_ticks = 10  # Change this value to adjust the number of ticks
    tick_step = total_residues // num_ticks
    if tick_step == 0:  # Ensure at least one tick per interval
        tick_step = 1
    plt.xticks(tick_positions[::tick_step], tick_labels[::tick_step], rotation=45)
    plt.yticks(tick_positions[::tick_step], tick_labels[::tick_step])


    # Show color legend:
    
    cbar = contact_probs_heatmap.collections[0].colorbar
    cbar.set_label('Contact Probability')


    contact_probs_heatmap_image = contact_probs_heatmap.get_figure()


    # Store which folder was used when creating the figure:
    
    contact_probs_heatmap_folder = output_folder



    #### Save Analysis Heatmaps ####


    if output_folder:
      folder_prefix = output_folder_model.split('/')[-1]
    if iptm_matrix_heatmap_image is not None and selected_integer_ending is not None and iptm_matrix_heatmap_folder == output_folder:
      path = os.path.join(output_folder_model,  "iptm_matrix_heatmap_" + folder_prefix + ".png")
      iptm_matrix_heatmap_image.savefig(path)
      print('Saved ipTM matrix heatmap at ' + path)
    if pae_heatmap_image is not None and selected_integer_ending is not None and pae_heatmap_folder == output_folder:
      path = os.path.join(output_folder_model, "pae_heatmap_" + folder_prefix + ".png")
      pae_heatmap_image.savefig(path)
      print('Saved pae heatmap at ' + path)
    if contact_probs_heatmap_image is not None and selected_integer_ending is not None and contact_probs_heatmap_folder == output_folder:
      path = os.path.join(output_folder_model,  "contact_probs_heatmap_" + folder_prefix + ".png")
      contact_probs_heatmap_image.savefig(path)
      print('Saved contact probability heatmap at ' + path)

    plt.close()

 
