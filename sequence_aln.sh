#!/bin/bash
#SBATCH --job-name Phy_trees   # give the job a name
#SBATCH -A  account    # specify the account
#SBATCH -t 0-48:00               # how much time?
#SBATCH --nodes=1                       # how many nodes?
#SBATCH --cpus-per-task=16      # 2 cores
#SBATCH --mem=75G                       # 50 GB memory

module purge
module load arcc/1.0
module load gcc/14.2.0
module load python/3.12.0
module load mafft
module load openjdk/17.0.8.1_1
module load iq-tree


# script for proteins equence Alignment
# M Santos 1 Dec 2023
# Edits B Romanjenko 17 Feb 2026

#alignment script
# align
for i in *.fasta
do mafft --auto --thread 6 --preservecase $i > $i.aln
done

## Individual Alignment Code

#psbA
#mafft --auto --thread 6 --preservecase psbA_sub_euk.fasta > psba_euk_out_r.aln

#psbB
#mafft --auto --thread 6 --preservecase psbB_sub_prok.fasta > psbb_prok_out_r.aln
#psbC
#mafft --auto --thread 6 --preservecase psbC_sub_euk.fasta > psbc_euk_out_r.aln
#psbD
mafft --auto --thread 6 --preservecase psbD_sub_euk.fasta > psbd_euk_out_r.aln
#psbO
#mafft --auto --thread 6 --preservecase psbo_sub_euk.fasta > psbo_euk_out_r.aln
#psbP
#mafft --auto --thread 6 --preservecase psbp_sub_euk.fasta > psbp_euk_out_r.aln

### IQ TREE code
#http://www.iqtree.org

# -p indicates a partitioned analysis that gives you a CONCAT species tree : All genes
# -S indicates to do single GENE TREES 
# Specify sequence type as either of DNA, AA, BIN, MORPH, CODON or NT2AA for DNA, amino-acid, binary, morphological, codon or DNA-to-AA-translated sequences. 
#####
## Set all of the roots to thermo synicasystus if available or another thermo ###
###psbA
iqtree2 -s /project/bbtrees/bromanje/from_beartooth_home/Research/Phytrees/data/split_anal_02172026/aligned/psba_euk_out_r.aln -nt AUTO -m MFP -bb 1000 -asr -o "OS_4UB6_Thermosynechococcusvulcanus|Chains_A__U_auth_a_|Photosystem_Q_B__protein|Thermosynechococcus_vulcanus__32053_" --prefix psba_euk_03022026 

###psbC
iqtree2 -s /project/bbtrees/bromanje/from_beartooth_home/Research/Phytrees/data/split_anal_02172026/aligned/psbc_euk_out_r.aln -nt AUTO -m MFP -bb 1000 -asr -o "OS_4UB6_Thermosynechococcusvulcanus|Chains_C__W_auth_c_|Photosystem_II_44_kDa_reaction_center_protein|Thermosynechococcus_vulcanus__32053_" --prefix psbc_euk_02172026
### psbD
iqtree2 -s /project/bbtrees/bromanje/from_beartooth_home/Research/Phytrees/data/split_anal_02172026/aligned/psbd_euk_out_r.aln -nt AUTO -m MFP -bb 1000 -asr -o "OS_4UB6_Thermosynechococcusvulcanus|Chains_D__X_auth_d_|Photosystem_II_D2_protein|Thermosynechococcus_vulcanus__32053_" --prefix psbd_euk_10082026

### psbO
iqtree2 -s /project/bbtrees/bromanje/from_beartooth_home/Research/Phytrees/data/split_analysis_11122025/aligned/psbo_euk_out_r.aln -nt AUTO -m MFP -bb 1000 -asr -o "sp|P0A431|PSBO_THEVB_Photosystem_II_extrinsic_protein_O_OS_Thermosynechococcus_vestitus__strain_NIES-2133_/_IAM_M-273_/_BP-1__OX_197221_GN_psbO_PE_1_SV_1" --prefix psbo_euk_01202026

###psbP
iqtree2 -s /project/bbtrees/bromanje/from_beartooth_home/Research/Phytrees/data/split_analysis_11122025/aligned/psbp_euk_out_r.aln -nt AUTO -m MFP -bb 1000 -asr -o "tr|F6D6K7|F6D6K7_METPW_Photosystem_II_oxygen_evolving_complex_protein_PsbP_OS_Methanobacterium_paludis__strain_DSM_25820_/_JCM_18151_/_SWAN1__OX_868131_GN_MSWAN_0685_PE_4_SV_1" --prefix psbp_euk_01202026 -redo 

iqtree2 -s /project/bbtrees/bromanje/from_beartooth_home/Research/Phytrees/data/split_analysis_11122025/aligned/psbp_euk_out_r.aln -m MFP  -asr -o "tr|F6D6K7|F6D6K7_METPW_Photosystem_II_oxygen_evolving_complex_protein_PsbP_OS_Methanobacterium_paludis__strain_DSM_25820_/_JCM_18151_/_SWAN1__OX_868131_GN_MSWAN_0685_PE_4_SV_1" --prefix psbp_euk_asr_01202026



