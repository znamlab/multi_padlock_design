from multi_padlock_design.snail_probes.makesnails import snailmaker
from pathlib import Path

MOs_v5 = snailmaker(Path('/nemo/lab/znamenskiyp/scratch/'),
                    panel_name = 'genes_MOs_v6', 
                    barcode_csv_path = '/nemo/lab/znamenskiyp/home/shared/code/multi_padlock_design/10-mer-weighted_panel_0.27_farthest_first_greedy_omp/10-mer-weighted_panel_0.27_farthest_first_greedy_omp.csv', 
                    plot_report = True, 
                    min_probes = 4,
                    sequencing_primer = 'GTCGGACTGTAGAACTCT')

MOs_v5.main()