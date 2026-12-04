#!/bin/bash
# Settings for the bash steps (1_download_qc and 2_taxonomy). Every script there sources this file.

# --- Project settings
PROJECT_NAME="stingless_bee_core_microbiome"
PROJECT_DIR=~/stingless_bee_core_microbiome
CONDA_ENV="qiime2-amplicon-2025.10"
EMAIL="your@email.com"   # required by NCBI for fondue

# --- Studies
# Each study has its SRA accessions, primers (biological primers only, no adapters)
# and DADA2 settings. The blocks were first made with 1_download_qc/00_prepare_accessions.sh.

STUDIES=(S1 S10_KWONG_A S10_KWONG_WK S11 S2 S4 S5 S6 S7 S8 S9)

# S3 (PRJNA1111860) has a block below but is not in STUDIES, so it is not processed.

# --- S1 | PRJNA906295 | V4
S1_ACCESSIONS=(
    SRR22164270  # Melipona interrupta (Brazil)
    SRR22164271  # Melipona seminigra (Brazil)
    SRR22164272  # Melipona seminigra (Brazil)
    SRR22164273  # Melipona seminigra (Brazil)
    SRR22164274  # Melipona fuliginosa (Brazil)
    SRR22164275  # Melipona fuliginosa (Brazil)
    SRR22164276  # Melipona fuliginosa (Brazil)
    SRR22164277  # Frieseomelitta varia (Brazil)
    SRR22164278  # Scaptotrigona polysticta (Brazil)
    SRR22164279  # Scaptotrigona polysticta (Brazil)
    SRR22164280  # Scaptotrigona polysticta (Brazil)
    SRR22164281  # Melipona lateralis (Brazil)
    SRR22164282  # Melipona lateralis (Brazil)
    SRR22164283  # Melipona lateralis (Brazil)
    SRR22164284  # Melipona interrupta (Brazil)
    SRR22164285  # Melipona interrupta (Brazil)
    SRR22164286  # Frieseomelitta varia (Brazil)
    SRR22164287  # Frieseomelitta varia (Brazil)
)
S1_PRIMER_F="GTGYCAGCMGCCGCGGTAA"
S1_PRIMER_R="GGACTACHVGGGTWTCTAAT"
S1_TRUNC_F=225
S1_TRUNC_R=188
S1_TRIM_LEFT_F=0
S1_TRIM_LEFT_R=0
S1_REGION="V4"

# --- S10_KWONG_A | PRJNA309422 | V4
S10_KWONG_A_ACCESSIONS=(
    SRR3209106  # Paratrigona lineata (Brazil)
    SRR3209109  # Paratrigona lineata (Brazil)
    SRR3209197  # Heterotrigona itama (Malaysia)
    SRR3209198  # Heterotrigona itama (Malaysia)
    SRR3209199  # Heterotrigona itama (Malaysia)
    SRR3209200  # Heterotrigona itama (Malaysia)
    SRR3209202  # Heterotrigona itama (Malaysia)
    SRR3209204  # Heterotrigona itama (Malaysia)
    SRR3209205  # Heterotrigona itama (Malaysia)
    SRR3209206  # Heterotrigona itama (Malaysia)
    SRR3209207  # Heterotrigona itama (Malaysia)
    SRR3209208  # Tetragonula fuscobalteata (Malaysia)
    SRR3208193  # Tetragonula fuscobalteata (Malaysia)
    SRR3209209  # Tetragonula fuscobalteata (Malaysia)
    SRR3209210  # Tetragonula fuscobalteata (Malaysia)
    SRR3209211  # Tetragonula fuscobalteata (Malaysia)
    SRR3209212  # Tetragonula fuscobalteata (Malaysia)
    SRR3209215  # Tetragonula fuscobalteata (Malaysia)
    SRR3209216  # Tetragonula fuscobalteata (Malaysia)
    SRR3209217  # Tetragonula fuscobalteata (Malaysia)
    SRR3209240  # Partamona epiphytophila (Brazil)
    SRR3209241  # Partamona epiphytophila (Brazil)
    SRR3209242  # Partamona epiphytophila (Brazil)
    SRR3209243  # Partamona epiphytophila (Brazil)
    SRR3209244  # Partamona epiphytophila (Brazil)
    SRR3209245  # Trigona spinipes (Brazil)
    SRR3209247  # Trigona spinipes (Brazil)
    SRR3209248  # Trigona spinipes (Brazil)
    SRR3209249  # Trigona spinipes (Brazil)
    SRR3209250  # Trigona spinipes (Brazil)
    SRR3209252  # Trigona hyalinata (Brazil)
    SRR3209253  # Trigona hyalinata (Brazil)
    SRR3209254  # Trigona hyalinata (Brazil)
    SRR3209255  # Trigona hyalinata (Brazil)
    SRR3209256  # Trigona hyalinata (Brazil)
    SRR3209263  # Trigona hyalinata (Brazil)
    SRR3209264  # Trigona hyalinata (Brazil)
    SRR3209265  # Trigona hyalinata (Brazil)
    SRR3209266  # Trigona hyalinata (Brazil)
    SRR3209267  # Trigona hyalinata (Brazil)
    SRR3209269  # Paratrigona lineata (Brazil)
    SRR3209270  # Plebeia droryana (Brazil)
    SRR3209271  # Paratrigona lineata (Brazil)
    SRR3209272  # Plebeia droryana (Brazil)
    SRR3209273  # Plebeia droryana (Brazil)
    SRR3209275  # Plebeia droryana (Brazil)
    SRR3209276  # Plebeia droryana (Brazil)
    SRR3209277  # Plebeia droryana (Brazil)
    SRR3209278  # Paratrigona lineata (Brazil)
    SRR3209279  # Paratrigona lineata (Brazil)
    SRR3209489  # Geniotrigona thoracica (Malaysia)
    SRR3209490  # Geniotrigona thoracica (Malaysia)
    SRR3209491  # Geniotrigona thoracica (Malaysia)
    SRR3209492  # Geniotrigona thoracica (Malaysia)
    SRR3209503  # Sundatrigona moorei (Malaysia)
    SRR3209505  # Tetragonula sirindhornae (Malaysia)
    SRR3209506  # Sundatrigona moorei (Malaysia)
    SRR3209507  # Sundatrigona moorei (Malaysia)
    SRR3209511  # Trigona spinipes (Brazil)
    SRR3209512  # Trigona spinipes (Brazil)
    SRR3209513  # Trigona spinipes (Brazil)
    SRR3209514  # Trigona spinipes (Brazil)
    SRR3209516  # Trigona spinipes (Brazil)
    SRR3209517  # Trigona spinipes (Brazil)
    SRR3209518  # Trigona hyalinata (Brazil)
    SRR3209519  # Trigona hyalinata (Brazil)
    SRR3209520  # Trigona hyalinata (Brazil)
    SRR3209521  # Trigona hyalinata (Brazil)
    SRR3209522  # Trigona hyalinata (Brazil)
    SRR3209523  # Trigona hyalinata (Brazil)
    SRR3209524  # Plebeia droryana (Brazil)
    SRR3209525  # Plebeia droryana (Brazil)
    SRR3209528  # Plebeia droryana (Brazil)
    SRR3209529  # Paratrigona lineata (Brazil)
    SRR3209530  # Paratrigona lineata (Brazil)
    SRR3209531  # Paratrigona lineata (Brazil)
    SRR3209540  # Tetragonula fuscobalteata (Malaysia)
    SRR3209541  # Tetragonula hockingsi (Australia)
    SRR3209543  # Tetragonula hockingsi (Australia)
    SRR3209544  # Tetragonula hockingsi (Australia)
    SRR3209545  # Austroplebeia symei (Australia)
    SRR3209567  # Austroplebeia symei (Australia)
    SRR3208196  # Austroplebeia symei (Australia)
    SRR3209580  # Austroplebeia symei (Australia)
    SRR3209581  # Austroplebeia symei (Australia)
    SRR3208198  # Austroplebeia symei (Australia)
    SRR3209582  # Austroplebeia symei (Australia)
    SRR3209583  # Austroplebeia symei (Australia)
    SRR3209584  # Tetragonula carbonaria (Australia)
    SRR3209585  # Tetragonula carbonaria (Australia)
    SRR3209587  # Tetragonula carbonaria (Australia)
    SRR3209588  # Tetragonula carbonaria (Australia)
    SRR3209589  # Tetragonula carbonaria (Australia)
    SRR3209590  # Tetragonula carbonaria (Australia)
)
S10_KWONG_A_PRIMER_F="GTGYCAGCMGCCGCGGTA"
S10_KWONG_A_PRIMER_R="GGACTACHVGGGTWTCTAAT"
S10_KWONG_A_ADAPTER_F="CTGTCTCTTATACACATCT"
S10_KWONG_A_ADAPTER_R="CTGTCTCTTATACACATCT"
S10_KWONG_A_TRUNC_F=102
S10_KWONG_A_TRUNC_R=215
S10_KWONG_A_TRIM_LEFT_F=0
S10_KWONG_A_TRIM_LEFT_R=0
S10_KWONG_A_REGION="V4"

# --- S10_KWONG_WK | PRJNA309422 | V4
S10_KWONG_WK_ACCESSIONS=(
    SRR3209152  # Geniotrigona thoracica (Malaysia)
    SRR3209624  # Geniotrigona thoracica (Malaysia)
    SRR3209625  # Geniotrigona thoracica (Malaysia)
    SRR3209626  # Geniotrigona thoracica (Malaysia)
    SRR3209627  # Geniotrigona thoracica (Malaysia)
    SRR3209629  # Geniotrigona thoracica (Malaysia)
    SRR3209630  # Geniotrigona thoracica (Malaysia)
    SRR3209646  # Heterotrigona itama (Malaysia)
    SRR3209647  # Heterotrigona itama (Malaysia)
    SRR3209648  # Heterotrigona itama (Malaysia)
    SRR3209649  # Heterotrigona itama (Malaysia)
    SRR3209650  # Heterotrigona itama (Malaysia)
    SRR3209651  # Heterotrigona itama (Malaysia)
    SRR3209660  # Heterotrigona itama (Malaysia)
    SRR3209661  # Heterotrigona itama (Malaysia)
    SRR3209662  # Heterotrigona itama (Malaysia)
    SRR3209663  # Heterotrigona itama (Malaysia)
    SRR3209666  # Heterotrigona itama (Malaysia)
    SRR3209667  # Heterotrigona itama (Malaysia)
    SRR3209682  # Tetragonula fuscobalteata (Malaysia)
    SRR3209683  # Tetragonula fuscobalteata (Malaysia)
    SRR3209684  # Tetragonula fuscobalteata (Malaysia)
    SRR3209685  # Tetragonula fuscobalteata (Malaysia)
    SRR3208150  # Tetragonula fuscobalteata (Malaysia)
    SRR3208151  # Tetragonula fuscobalteata (Malaysia)
    SRR3208276  # Sundatrigona moorei (Malaysia)
    SRR3208277  # Sundatrigona moorei (Malaysia)
    SRR3208278  # Sundatrigona moorei (Malaysia)
    SRR3208279  # Tetragonula sirindhornae (Malaysia)
    SRR3208280  # Sundatrigona moorei (Malaysia)
    SRR3208281  # Sundatrigona moorei (Malaysia)
    SRR3208165  # Tetragonula fuscobalteata (Malaysia)
    SRR3208166  # Tetragonula fuscobalteata (Malaysia)
    SRR3208173  # Trigona spinipes (Brazil)
    SRR3208174  # Trigona spinipes (Brazil)
    SRR3208176  # Trigona spinipes (Brazil)
    SRR3208177  # Trigona hyalinata (Brazil)
    SRR3208178  # Trigona hyalinata (Brazil)
    SRR3208179  # Trigona hyalinata (Brazil)
    SRR3208180  # Paratrigona lineata (Brazil)
    SRR3208181  # Paratrigona lineata (Brazil)
)

# Excluded samples
	# SRR3209061  # Sundatrigona moorei (Malaysia)
	# SRR3209063  # Sundatrigona moorei (Malaysia)
	# SRR3209064  # Sundatrigona moorei (Malaysia)
	# SRR3209065  # Tetragonula sirindhornae (Malaysia)
	# SRR3209066  # Sundatrigona moorei (Malaysia)
	# SRR3209067  # Sundatrigona moorei (Malaysia)
	# SRR3209091  # Tetragonula fuscobalteata (Malaysia)
	# SRR3209092  # Tetragonula fuscobalteata (Malaysia)
	# SRR3209100  # Trigona spinipes (Brazil)
	# SRR3209101  # Trigona spinipes (Brazil)	
	# SRR3209102  # Trigona spinipes (Brazil)
	# SRR3209103  # Trigona hyalinata (Brazil)
	# SRR3209104  # Trigona hyalinata (Brazil)
	# SRR3209105  # Trigona hyalinata (Brazil)
	# SRR3209110  # Paratrigona lineata (Brazil)
	# SRR3209111  # Paratrigona lineata (Brazil)
	# SRR3209691  # Heterotrigona itama (Malaysia)
	# SRR3209628  # Heterotrigona itama (Malaysia)
	# SRR3209696  # Heterotrigona itama (Malaysia)
	# SRR3209715  # Tetragonula fuscobalteata (Malaysia)
	# SRR3209693  # Heterotrigona itama (Malaysia)
	# SRR3209189  # Geniotrigona thoracica (Malaysia)
	# SRR3209712  # Tetragonula fuscobalteata (Malaysia)
	# SRR3209718  # Tetragonula fuscobalteata (Malaysia)
	# SRR3209714  # Tetragonula fuscobalteata (Malaysia)
	# SRR3209176  # Geniotrigona thoracica (Malaysia)
	# SRR3209694  # Heterotrigona itama (Malaysia)
	# SRR3209716  # Tetragonula fuscobalteata (Malaysia)
	# SRR3209690  # Heterotrigona itama (Malaysia)
	# SRR3209164  # Geniotrigona thoracica (Malaysia)
	# SRR3209695  # Heterotrigona itama (Malaysia)
	# SRR3209213  # Geniotrigona thoracica (Malaysia)
	# SRR3209542  # Heterotrigona itama (Malaysia)
	# SRR3209717  # Tetragonula fuscobalteata (Malaysia)
	# SRR3209611  # Heterotrigona itama (Malaysia)
	# SRR3209152  # Geniotrigona thoracica (Malaysia)
	# SRR3209599  # Heterotrigona itama (Malaysia)
	# SRR3209640  # Heterotrigona itama (Malaysia)
	# SRR3209586  # Heterotrigona itama (Malaysia)
	# SRR3209201  # Geniotrigona thoracica (Malaysia)

S10_KWONG_WK_PRIMER_F="GTGCCAGCMGCCGCGGTAA"
S10_KWONG_WK_PRIMER_R="GGACTACHVGGGTWTCTAAT"
S10_KWONG_WK_TRUNC_F=240
S10_KWONG_WK_TRUNC_R=140
S10_KWONG_WK_MAX_EE=5
S10_KWONG_WK_TRIM_LEFT_F=10
S10_KWONG_WK_TRIM_LEFT_R=0
S10_KWONG_WK_REGION="V4"

# --- S11 | PRJNA753230 | V3V4
S11_ACCESSIONS=(
    SRR15497158  # Tetragonula pagdeni (Thailand)
    SRR15497159  # Tetragonula pagdeni (Thailand)
    SRR15497160  # Tetragonula pagdeni (Thailand)
    SRR15497161  # Tetragonula pagdeni (Thailand)
    SRR15497162  # Tetragonula pagdeni (Thailand)
    SRR15497163  # Tetragonula pagdeni (Thailand)
)
S11_PRIMER_F="CCTAYGGGRBGCASCAG"
S11_PRIMER_R="GGACTACNNGGGTATCTAAT"
S11_TRUNC_F=279
S11_TRUNC_R=270
S11_TRIM_LEFT_F=0
S11_TRIM_LEFT_R=0
S11_REGION="V3V4"

# --- S2 | PRJNA678404 | V3V4
S2_ACCESSIONS=(
    SRR13060480  # Melipona asilvai (Brazil)
    SRR13060481  # Melipona asilvai (Brazil)
    SRR13060482  # Melipona asilvai (Brazil)
    SRR13060477  # Melipona mandacaia (Brazil)
    SRR13060478  # Melipona mandacaia (Brazil)
    SRR13060479  # Melipona mandacaia (Brazil)
    SRR13060487  # Melipona mandacaia (Brazil)
    SRR13060546  # Melipona mandacaia (Brazil)
    SRR13060547  # Melipona mandacaia (Brazil)
    SRR13060441  # Melipona bicolor (Brazil)
    SRR13060442  # Melipona bicolor (Brazil)
    SRR13060443  # Melipona bicolor (Brazil)
    SRR13060427  # Melipona quadrifasciata (Brazil)
    SRR13060438  # Melipona quadrifasciata (Brazil)
    SRR13060444  # Melipona quadrifasciata (Brazil)
    SRR13060445  # Melipona quadrifasciata (Brazil)
    SRR13060446  # Melipona quadrifasciata (Brazil)
    SRR13060447  # Melipona quadrifasciata (Brazil)
    SRR13060473  # Melipona quadrifasciata (Brazil)
    SRR13060483  # Melipona quadrifasciata (Brazil)
    SRR13060489  # Melipona quadrifasciata (Brazil)
    SRR13060500  # Melipona quadrifasciata (Brazil)
    SRR13060511  # Melipona quadrifasciata (Brazil)
    SRR13060534  # Melipona quadrifasciata (Brazil)
    SRR13060535  # Melipona quadrifasciata (Brazil)
    SRR13060551  # Melipona quadrifasciata (Brazil)
    SRR13060552  # Melipona quadrifasciata (Brazil)
    SRR13060554  # Melipona quadrifasciata (Brazil)
    SRR13060555  # Melipona quadrifasciata (Brazil)
    SRR13060556  # Melipona quadrifasciata (Brazil)
    SRR13060557  # Melipona quadrifasciata (Brazil)
    SRR13060565  # Melipona quadrifasciata (Brazil)
    SRR13060566  # Melipona quadrifasciata (Brazil)
    SRR13060567  # Melipona quadrifasciata (Brazil)
    SRR13060470  # Melipona rufiventris (Brazil)
    SRR13060471  # Melipona rufiventris (Brazil)
    SRR13060472  # Melipona rufiventris (Brazil)
    SRR13060464  # Melipona interrupta (Brazil)
    SRR13060465  # Melipona interrupta (Brazil)
    SRR13060466  # Melipona interrupta (Brazil)
    SRR13060440  # Melipona mondury (Brazil)
    SRR13060484  # Melipona mondury (Brazil)
    SRR13060553  # Melipona mondury (Brazil)
    SRR13060564  # Melipona mondury (Brazil)
    SRR13060568  # Melipona mondury (Brazil)
    SRR13060569  # Melipona mondury (Brazil)
    SRR13060485  # Melipona quadrifasciata (Brazil)
    SRR13060486  # Melipona quadrifasciata (Brazil)
    SRR13060561  # Melipona quadrifasciata (Brazil)
    SRR13060562  # Melipona quadrifasciata (Brazil)
    SRR13060563  # Melipona quadrifasciata (Brazil)
    SRR13060548  # Melipona rufiventris (Brazil)
    SRR13060549  # Melipona rufiventris (Brazil)
    SRR13060550  # Melipona rufiventris (Brazil)
    SRR13060416  # Melipona rufiventris (Brazil)
    SRR13060522  # Melipona rufiventris (Brazil)
    SRR13060533  # Melipona rufiventris (Brazil)
    SRR13060558  # Melipona marginata (Brazil)
    SRR13060559  # Melipona marginata (Brazil)
    SRR13060560  # Melipona marginata (Brazil)
    SRR13060448  # Melipona scutellaris (Brazil)
    SRR13060449  # Melipona scutellaris (Brazil)
    SRR13060454  # Melipona scutellaris (Brazil)
    SRR13060474  # Melipona seminigra (Brazil)
    SRR13060475  # Melipona seminigra (Brazil)
    SRR13060476  # Melipona seminigra (Brazil)
    SRR13060467  # Melipona subnitida (Brazil)
    SRR13060468  # Melipona subnitida (Brazil)
    SRR13060469  # Melipona subnitida (Brazil)
    SRR13060428  # Tetragonisca angustula (Brazil)
    SRR13060429  # Tetragonisca angustula (Brazil)
    SRR13060430  # Tetragonisca angustula (Brazil)
    SRR13060431  # Tetragonisca angustula (Brazil)
    SRR13060432  # Tetragonisca angustula (Brazil)
    SRR13060433  # Tetragonisca angustula (Brazil)
    SRR13060434  # Tetragonisca angustula (Brazil)
    SRR13060435  # Tetragonisca angustula (Brazil)
)
S2_PRIMER_F="CCTAYGGGRBGCASCAG"
S2_PRIMER_R="GGACTACNNGGGTATCTAAT"
S2_TRUNC_F=221
S2_TRUNC_R=218
S2_TRIM_LEFT_F=0
S2_TRIM_LEFT_R=0
S2_REGION="V3V4"

# --- S3 | PRJNA1111860 | V1V3
S3_ACCESSIONS=(
    SRR29039639  # Melipona quadrifasciata (Brazil)
    SRR29039640  # Melipona quadrifasciata (Brazil)
    SRR29039641  # Melipona quadrifasciata (Brazil)
    SRR29039642  # Melipona mondury (Brazil)
    SRR29039643  # Melipona mondury (Brazil)
    SRR29039659  # Melipona bicolor (Brazil)
    SRR29039669  # Melipona mondury (Brazil)
    SRR29039672  # Melipona bicolor (Brazil)
    SRR29039673  # Melipona bicolor (Brazil)
)
S3_PRIMER_F="AGRGTTTGATCMTGGCTCAG"
S3_PRIMER_R="GTNTTACNGCGGCKGCTG"
S3_TRUNC_F=230
S3_TRUNC_R=200
S3_TRIM_LEFT_F=0
S3_TRIM_LEFT_R=0
S3_LAYOUT="single"
S3_REGION="V1V3"

# --- S4 | PRJNA776526 | V3V4
S4_ACCESSIONS=(
    SRR16642744  # Dactylurina schmidti (Kenya)
    SRR16642745  # Dactylurina schmidti (Kenya)
    SRR16642733  # Dactylurina schmidti (Kenya)
    SRR16642722  # Dactylurina schmidti (Kenya)
    SRR16642711  # Dactylurina schmidti (Kenya)
    SRR16642756  # Dactylurina schmidti (Kenya)
    SRR16642752  # Dactylurina schmidti (Kenya)
    SRR16642753  # Dactylurina schmidti (Kenya)
    SRR16642754  # Dactylurina schmidti (Kenya)
    SRR16642746  # Dactylurina schmidti (Kenya)
    SRR16642743  # Hypotrigona spp. (Kenya)
    SRR16642742  # Hypotrigona spp. (Kenya)
    SRR16642741  # Hypotrigona spp. (Kenya)
    SRR16642740  # Hypotrigona spp. (Kenya)
    SRR16642739  # Hypotrigona spp. (Kenya)
    SRR16642738  # Hypotrigona spp. (Kenya)
    SRR16642737  # Hypotrigona spp. (Kenya)
    SRR16642736  # Hypotrigona spp. (Kenya)
    SRR16642735  # Hypotrigona spp. (Kenya)
    SRR16642734  # Hypotrigona spp. (Kenya)
    SRR16642732  # Liotrigona spp. (Kenya)
    SRR16642731  # Liotrigona spp. (Kenya)
    SRR16642730  # Liotrigona spp. (Kenya)
    SRR16642729  # Liotrigona spp. (Kenya)
    SRR16642728  # Meliponula bocandei (Kenya)
    SRR16642727  # Meliponula bocandei (Kenya)
    SRR16642726  # Meliponula bocandei (Kenya)
    SRR16642725  # Meliponula bocandei (Kenya)
    SRR16642724  # Meliponula bocandei (Kenya)
    SRR16642723  # Meliponula bocandei (Kenya)
    SRR16642721  # Meliponula bocandei (Kenya)
    SRR16642720  # Meliponula bocandei (Kenya)
    SRR16642718  # Meliponula ferruginea (Kenya)
    SRR16642719  # Meliponula ferruginea (Kenya)
    SRR16642717  # Meliponula ferruginea (Kenya)
    SRR16642716  # Meliponula ferruginea (Kenya)
    SRR16642715  # Meliponula ferruginea (Kenya)
    SRR16642714  # Meliponula ferruginea (Kenya)
    SRR16642713  # Meliponula ferruginea (Kenya)
    SRR16642712  # Meliponula ferruginea (Kenya)
    SRR16642710  # Meliponula ferruginea (Kenya)
    SRR16642765  # Meliponula ferruginea (Kenya)
    SRR16642764  # Meliponula lendliana (Kenya)
    SRR16642763  # Meliponula lendliana (Kenya)
    SRR16642762  # Meliponula lendliana (Kenya)
    SRR16642760  # Meliponula togoensis (Kenya)
    SRR16642761  # Meliponula togoensis (Kenya)
    SRR16642759  # Meliponula togoensis (Kenya)
    SRR16642758  # Meliponula togoensis (Kenya)
    SRR16642757  # Meliponula togoensis (Kenya)
    SRR16642755  # Meliponula togoensis (Kenya)
    SRR16642747  # Meliponula togoensis (Kenya)
    SRR16642748  # Meliponula togoensis (Kenya)
    SRR16642749  # Meliponula togoensis (Kenya)
    SRR16642750  # Meliponula togoensis (Kenya)
)
S4_PRIMER_F="CCTAYGGGRBGCASCAG"
S4_PRIMER_R="GGACTACNNGGGTATCTAAT"
S4_TRUNC_F=281
S4_TRUNC_R=240
S4_TRIM_LEFT_F=0
S4_TRIM_LEFT_R=0
S4_REGION="V3V4"

# --- S5 | PRJNA685028 |
S5_ACCESSIONS=(
    SRR13249848  # Lepidotrigona ventralis (China)
    SRR13249849  # Lepidotrigona terminata (China)
    SRR13249850  # Lepidotrigona terminata (China)
    SRR13249851  # Lepidotrigona terminata (China)
    SRR13249852  # Lepidotrigona terminata (China)
    SRR13249853  # Lepidotrigona terminata (China)
    SRR13249854  # Tetragonula pagdeni (China)
    SRR13249855  # Tetragonula pagdeni (China)
    SRR13249856  # Tetragonula pagdeni (China)
    SRR13249857  # Tetragonula pagdeni (China)
    SRR13249858  # Tetragonula pagdeni (China)
    SRR13249859  # Tetragonula pagdeni (China)
    SRR13249860  # Tetragonula pagdeni (China)
    SRR13249861  # Tetragonula pagdeni (China)
    SRR13249862  # Lepidotrigona terminata (China)
    SRR13249863  # Tetragonula pagdeni (China)
    SRR13249864  # Tetragonula pagdeni (China)
    SRR13249865  # Tetragonula pagdeni (China)
    SRR13249866  # Tetragonula pagdeni (China)
    SRR13249867  # Tetragonula pagdeni (China)
    SRR13249868  # Tetragonula pagdeni (China)
    SRR13249869  # Tetragonula pagdeni (China)
    SRR13249870  # Tetragonula pagdeni (China)
    SRR13249871  # Tetragonula pagdeni (China)
    SRR13249872  # Tetragonula pagdeni (China)
    SRR13249873  # Lepidotrigona terminata (China)
    SRR13249874  # Tetragonula pagdeni (China)
    SRR13249875  # Tetragonula pagdeni (China)
    SRR13249876  # Tetragonula pagdeni (China)
    SRR13249877  # Lepidotrigona ventralis (China)
    SRR13249878  # Lepidotrigona ventralis (China)
    SRR13249879  # Lepidotrigona ventralis (China)
    SRR13249880  # Lepidotrigona ventralis (China)
    SRR13249881  # Lepidotrigona ventralis (China)
    SRR13249882  # Lepidotrigona ventralis (China)
    SRR13249883  # Lepidotrigona ventralis (China)
    SRR13249884  # Lepidotrigona terminata (China)
    SRR13249885  # Lepidotrigona terminata (China)
)
S5_PRIMER_F="ACTCCTACGGGAGGCAGCAG"
S5_PRIMER_R="GGACTACHVGGGTWTCTAAT"
S5_TRUNC_F=271
S5_TRUNC_R=257
S5_MAX_EE=5
S5_TRIM_LEFT_F=0
S5_TRIM_LEFT_R=0
S5_REGION="V3V4"

# --- S6 | PRJNA1374264 | V4V5
S6_ACCESSIONS=(
    SRR36359685  # Melipona capixaba (Brazil)
    SRR36359684  # Melipona capixaba (Brazil)
    SRR36359673  # Melipona capixaba (Brazil)
    SRR36359662  # Melipona capixaba (Brazil)
    SRR36359661  # Melipona capixaba (Brazil)
    SRR36359660  # Melipona capixaba (Brazil)
    SRR36359659  # Melipona capixaba (Brazil)
    SRR36359658  # Melipona capixaba (Brazil)
    SRR36359680  # Melipona mondury (Brazil)
    SRR36359679  # Melipona mondury (Brazil)
    SRR36359678  # Melipona mondury (Brazil)
    SRR36359677  # Melipona mondury (Brazil)
    SRR36359676  # Melipona mondury (Brazil)
    SRR36359675  # Melipona mondury (Brazil)
)
S6_PRIMER_F="GTGCCAGCMGCCGCGGTAA"
S6_PRIMER_R="CCGYCAATTYMTTTRAGTTT"
S6_TRUNC_F=276
S6_TRUNC_R=275
S6_TRIM_LEFT_F=0
S6_TRIM_LEFT_R=0
S6_REGION="V4V5"

# --- S7 | PRJNA749807 | V5V6
S7_ACCESSIONS=(
    SRR15296798  # Melipona costaricensis (Costa Rica)
    SRR15296758  # Melipona panamica (Costa Rica)
    SRR15296757  # Melipona panamica (Costa Rica)
    SRR15296797  # Melipona panamica (Costa Rica)
    SRR15296818  # Oxytrigona mellicolor (Costa Rica)
    SRR15296816  # Paratrigona opaca (Costa Rica)
    SRR15296713  # Partamona musarum (Costa Rica)
    SRR15296715  # Partamona musarum (Costa Rica)
    SRR15296716  # Partamona musarum (Costa Rica)
    SRR15296718  # Partamona musarum (Costa Rica)
    SRR15296722  # Partamona musarum (Costa Rica)
    SRR15296735  # Partamona musarum (Costa Rica)
    SRR15296738  # Partamona musarum (Costa Rica)
    SRR15296739  # Partamona musarum (Costa Rica)
    SRR15296786  # Partamona musarum (Costa Rica)
    SRR15296787  # Partamona musarum (Costa Rica)
    SRR15296788  # Partamona musarum (Costa Rica)
    SRR15296790  # Partamona musarum (Costa Rica)
    SRR15296801  # Partamona musarum (Costa Rica)
    SRR15296859  # Partamona musarum (Costa Rica)
    SRR15296867  # Partamona musarum (Costa Rica)
    SRR15296869  # Partamona musarum (Costa Rica)
    SRR15296870  # Partamona musarum (Costa Rica)
    SRR15296724  # Partamona musarum (Costa Rica)
    SRR15296736  # Partamona musarum (Costa Rica)
    SRR15296785  # Partamona musarum (Costa Rica)
    SRR15296864  # Partamona musarum (Costa Rica)
    SRR15296873  # Partamona musarum (Costa Rica)
    SRR15296874  # Partamona musarum (Costa Rica)
    SRR15296875  # Partamona musarum (Costa Rica)
    SRR15296881  # Partamona musarum (Costa Rica)
    SRR15296882  # Partamona musarum (Costa Rica)
    SRR15296769  # Partamona orizabaensis (Costa Rica)
    SRR15296783  # Partamona orizabaensis (Costa Rica)
    SRR15296784  # Partamona orizabaensis (Costa Rica)
    SRR15296819  # Partamona orizabaensis (Costa Rica)
    SRR15296820  # Partamona orizabaensis (Costa Rica)
    SRR15296821  # Partamona orizabaensis (Costa Rica)
    SRR15296822  # Partamona orizabaensis (Costa Rica)
    SRR15296841  # Partamona orizabaensis (Costa Rica)
    SRR15296843  # Partamona orizabaensis (Costa Rica)
    SRR15296844  # Partamona orizabaensis (Costa Rica)
    SRR15296849  # Partamona orizabaensis (Costa Rica)
    SRR15296850  # Partamona orizabaensis (Costa Rica)
    SRR15296851  # Partamona orizabaensis (Costa Rica)
    SRR15296750  # Partamona orizabaensis (Costa Rica)
    SRR15296741  # Plebeia flavoscutellata (nom. nud.) (Costa Rica)
    SRR15296742  # Plebeia flavoscutellata (nom. nud.) (Costa Rica)
    SRR15296774  # Plebeia flavoscutellata (nom. nud.) (Costa Rica)
    SRR15296775  # Plebeia flavoscutellata (nom. nud.) (Costa Rica)
    SRR15296779  # Plebeia flavoscutellata (nom. nud.) (Costa Rica)
    SRR15296811  # Plebeia flavoscutellata (nom. nud.) (Costa Rica)
    SRR15296817  # Plebeia flavoscutellata (nom. nud.) (Costa Rica)
    SRR15296828  # Plebeia flavoscutellata (nom. nud.) (Costa Rica)
    SRR15296830  # Plebeia flavoscutellata (nom. nud.) (Costa Rica)
    SRR15296831  # Plebeia flavoscutellata (nom. nud.) (Costa Rica)
    SRR15296832  # Plebeia flavoscutellata (nom. nud.) (Costa Rica)
    SRR15296833  # Plebeia flavoscutellata (nom. nud.) (Costa Rica)
    SRR15296834  # Plebeia flavoscutellata (nom. nud.) (Costa Rica)
    SRR15296836  # Plebeia flavoscutellata (nom. nud.) (Costa Rica)
    SRR15296845  # Plebeia flavoscutellata (nom. nud.) (Costa Rica)
    SRR15296848  # Plebeia flavoscutellata (nom. nud.) (Costa Rica)
    SRR15296813  # Plebeia flavoscutellata (nom. nud.) (Costa Rica)
    SRR15296744  # Scaptotrigona sp. (Costa Rica)
    SRR15296745  # Scaptotrigona sp. (Costa Rica)
    SRR15296725  # Scaptotrigona wheeleri (Costa Rica)
    SRR15296792  # Scaptotrigona wheeleri (Costa Rica)
    SRR15296733  # Scaura argyrea (Costa Rica)
    SRR15296732  # Scaura argyrea (Costa Rica)
    SRR15296749  # Tetragonisca angustula (Costa Rica)
    SRR15296762  # Tetragonisca angustula (Costa Rica)
    SRR15296766  # Tetragonisca angustula (Costa Rica)
    SRR15296770  # Tetragonisca angustula (Costa Rica)
    SRR15296805  # Tetragonisca angustula (Costa Rica)
    SRR15296806  # Tetragonisca angustula (Costa Rica)
    SRR15296807  # Tetragonisca angustula (Costa Rica)
    SRR15296826  # Tetragonisca angustula (Costa Rica)
    SRR15296835  # Tetragonisca angustula (Costa Rica)
    SRR15296714  # Tetragonisca angustula (Costa Rica)
    SRR15296773  # Tetragonisca angustula (Costa Rica)
    SRR15296812  # Tetragonisca angustula (Costa Rica)
    SRR15296815  # Tetragonisca angustula (Costa Rica)
    SRR15296825  # Tetragonisca angustula (Costa Rica)
    SRR15296885  # Tetragonisca angustula (Costa Rica)
    SRR15296778  # Tetragonisca buchwaldi (Costa Rica)
    SRR15296780  # Tetragonisca buchwaldi (Costa Rica)
    SRR15296810  # Tetragonisca buchwaldi (Costa Rica)
    SRR15296777  # Tetragonisca buchwaldi (Costa Rica)
    SRR15296781  # Tetragonisca buchwaldi (Costa Rica)
    SRR15296824  # Tetragonisca buchwaldi (Costa Rica)
    SRR15296776  # Trigona corvina (Costa Rica)
    SRR15296782  # Trigona corvina (Costa Rica)
    SRR15296837  # Trigona corvina (Costa Rica)
    SRR15296838  # Trigona corvina (Costa Rica)
    SRR15296839  # Trigona corvina (Costa Rica)
    SRR15296840  # Trigona corvina (Costa Rica)
    SRR15296814  # Trigona corvina (Costa Rica)
    SRR15296823  # Trigona corvina (Costa Rica)
    SRR15296720  # Trigona ferricauda (Costa Rica)
    SRR15296721  # Trigona ferricauda (Costa Rica)
    SRR15296726  # Trigona ferricauda (Costa Rica)
    SRR15296746  # Trigona ferricauda (Costa Rica)
    SRR15296751  # Trigona ferricauda (Costa Rica)
    SRR15296752  # Trigona ferricauda (Costa Rica)
    SRR15296753  # Trigona ferricauda (Costa Rica)
    SRR15296754  # Trigona ferricauda (Costa Rica)
    SRR15296755  # Trigona ferricauda (Costa Rica)
    SRR15296759  # Trigona ferricauda (Costa Rica)
    SRR15296760  # Trigona ferricauda (Costa Rica)
    SRR15296764  # Trigona ferricauda (Costa Rica)
    SRR15296789  # Trigona ferricauda (Costa Rica)
    SRR15296842  # Trigona ferricauda (Costa Rica)
    SRR15296868  # Trigona ferricauda (Costa Rica)
    SRR15296719  # Trigona ferricauda (Costa Rica)
    SRR15296793  # Trigona ferricauda (Costa Rica)
    SRR15296795  # Trigona ferricauda (Costa Rica)
    SRR15296796  # Trigona ferricauda (Costa Rica)
    SRR15296799  # Trigona ferricauda (Costa Rica)
    SRR15296800  # Trigona ferricauda (Costa Rica)
    SRR15296717  # Trigona fulviventris (Costa Rica)
    SRR15296723  # Trigona fulviventris (Costa Rica)
    SRR15296734  # Trigona fulviventris (Costa Rica)
    SRR15296767  # Trigona fulviventris (Costa Rica)
    SRR15296768  # Trigona fulviventris (Costa Rica)
    SRR15296771  # Trigona fulviventris (Costa Rica)
    SRR15296772  # Trigona fulviventris (Costa Rica)
    SRR15296827  # Trigona fulviventris (Costa Rica)
    SRR15296829  # Trigona fulviventris (Costa Rica)
    SRR15296846  # Trigona fulviventris (Costa Rica)
    SRR15296847  # Trigona fulviventris (Costa Rica)
    SRR15296878  # Trigona fulviventris (Costa Rica)
    SRR15296740  # Trigona necrophaga (Costa Rica)
    SRR15296743  # Trigona necrophaga (Costa Rica)
    SRR15296747  # Trigona necrophaga (Costa Rica)
    SRR15296748  # Trigona necrophaga (Costa Rica)
    SRR15296756  # Trigona necrophaga (Costa Rica)
    SRR15296763  # Trigona necrophaga (Costa Rica)
    SRR15296791  # Trigona necrophaga (Costa Rica)
    SRR15296802  # Trigona necrophaga (Costa Rica)
    SRR15296803  # Trigona necrophaga (Costa Rica)
    SRR15296804  # Trigona necrophaga (Costa Rica)
    SRR15296808  # Trigona necrophaga (Costa Rica)
    SRR15296809  # Trigona necrophaga (Costa Rica)
    SRR15296871  # Trigona necrophaga (Costa Rica)
    SRR15296761  # Trigona necrophaga (Costa Rica)
    SRR15296794  # Trigona necrophaga (Costa Rica)
    SRR15296876  # Trigona necrophaga (Costa Rica)
    SRR15296877  # Trigona necrophaga (Costa Rica)
    SRR15296879  # Trigona necrophaga (Costa Rica)
    SRR15296880  # Trigona necrophaga (Costa Rica)
    SRR15296883  # Trigona necrophaga (Costa Rica)
    SRR15296884  # Trigona necrophaga (Costa Rica)
    SRR15296727  # Trigona silvestriana (Costa Rica)
    SRR15296728  # Trigona silvestriana (Costa Rica)
    SRR15296729  # Trigona silvestriana (Costa Rica)
    SRR15296730  # Trigona silvestriana (Costa Rica)
    SRR15296731  # Trigona silvestriana (Costa Rica)
    SRR15296737  # Trigona silvestriana (Costa Rica)
    SRR15296872  # Trigona silvestriana (Costa Rica)
)
S7_PRIMER_F="CMGGATTAGATACCCKGG"
S7_PRIMER_R="AGGGTTGCGCTCGTTG"
S7_TRUNC_F=288
S7_TRUNC_R=252
S7_TRIM_LEFT_F=0
S7_TRIM_LEFT_R=20
S7_MAX_EE=5
S7_REGION="V5V6"

# --- S8 | PRJNA1234212 | V3V4
S8_ACCESSIONS=(
    SRR32637273  # Melipona yucatanica (Mexico)
    SRR32637274  # Melipona yucatanica (Mexico)
    SRR32637275  # Melipona beecheii (Mexico)
    SRR32637279  # Melipona beecheii (Mexico)
    SRR32637280  # Melipona beecheii (Mexico)
    SRR32637282  # Melipona beecheii (Mexico)
    SRR32637276  # Melipona beecheii (Mexico)
    SRR32637277  # Melipona yucatanica (Mexico)
    SRR32637278  # Melipona yucatanica (Mexico)
    SRR32637281  # Melipona yucatanica (Mexico)
)
S8_PRIMER_F="CCTAYGGGGYGCWGCAG"
S8_PRIMER_R="GACTACNVGGGTMTCTAATCC"
S8_TRUNC_F=296
S8_TRUNC_R=268
S8_TRIM_LEFT_F=3
S8_TRIM_LEFT_R=3
S8_REGION="V3V4"

# --- S9 | PRJNA1020169 | V3V4
S9_ACCESSIONS=(
    SRR26149407  # Melipona scutellaris (Brazil)
    SRR26149408  # Melipona scutellaris (Brazil)
    SRR26149409  # Melipona scutellaris (Brazil)
    SRR26149410  # Melipona scutellaris (Brazil)
    SRR26149411  # Melipona scutellaris (Brazil)
    SRR26149412  # Melipona scutellaris (Brazil)
    SRR26149413  # Melipona scutellaris (Brazil)
    SRR26149414  # Melipona scutellaris (Brazil)
    SRR26149416  # Melipona scutellaris (Brazil)
    SRR26149436  # Melipona scutellaris (Brazil)
    SRR26149438  # Melipona scutellaris (Brazil)
    SRR26149439  # Melipona scutellaris (Brazil)
    SRR26149440  # Melipona scutellaris (Brazil)
    SRR26149441  # Melipona scutellaris (Brazil)
    SRR26149442  # Melipona scutellaris (Brazil)
    SRR26149443  # Melipona scutellaris (Brazil)
    SRR26149444  # Melipona scutellaris (Brazil)
    SRR26149445  # Melipona scutellaris (Brazil)
)
S9_PRIMER_F="CCTACGGGNGGWGCAG"
S9_PRIMER_R="GACTACHVGGGTATCTAATCC"
S9_TRUNC_F=255
S9_TRUNC_R=235
S9_MIN_OVERLAP=8
S9_MAX_EE=8
# The original run used trunc_q = 2 for S9 (provenance of qiime2/S9/table.qza).
S9_TRUNC_Q=2
S9_TRIM_LEFT_F=0
S9_TRIM_LEFT_R=0
S9_REGION="V3V4"



# --- To add a study, add its label to STUDIES and a block like this:
# SX_ACCESSIONS=(SRR.... SRR....)
# SX_PRIMER_F="PRIMER_SEQUENCE"
# SX_PRIMER_R="PRIMER_SEQUENCE"
# SX_TRUNC_F=230
# SX_TRUNC_R=200
# SX_TRIM_LEFT_F=0
# SX_TRIM_LEFT_R=0
# SX_REGION="V3V4"


S7_ALREADY_TRIMMED=true
S8_ALREADY_TRIMMED=true
S10_KWONG_WK_ALREADY_TRIMMED=true

# --- SILVA classifier (full length, used for every amplicon region)
CLASSIFIER=$PROJECT_DIR/classifier/classifier_silva138_fulllength.qza
CLASSIFIER_URL="https://data.qiime2.org/classifiers/sklearn-1.4.2/silva/silva-138-99-nb-classifier.qza"

# --- DADA2 settings
DADA2_THREADS=0          # 0 = all cores
DADA2_MIN_OVERLAP=8      # minimum overlap to merge read pairs
DADA2_MAX_EE=2
DADA2_TRUNC_Q=2


# --- Core microbiome thresholds (used in R analysis)
PREVALENCE_THRESHOLD=0.70    # 70 % of samples
ABUNDANCE_THRESHOLD=0.001    # 0.1 % minimum relative abundance
