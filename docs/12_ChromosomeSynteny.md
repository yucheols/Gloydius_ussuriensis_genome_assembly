## 12) Chromosomal macrosynteny
### Step 1: Setup directory and prepare data downloads
First, set up a directory for synteny analyses.
```sh
# under the "G_ussuriensis_Chromo" directory
mkdir -p synteny/
```

Activate the conda env to access NCBI Datasets CLI
```sh
conda activate ncbi_datasets
```

### Step 2: Download assemblies
There are several chromosom-level snake reference genome assemblies, especially viperid assemblies, available. We can use these to investigate the synteny across species. Along with *C. adamanteus*, *C. viridis*, and *V. berus* assemblies, we will download eight additional assemblies. These additional species are: *Cerastes gasperettii*, *Bothrops insularis*, *Gloydius shedaoensis*, *Naja naja*, *Elaphe schrenckii*, *Candoia aspera*, *Xenopeltis unicolor*, *Argyrophis diardii*.

First, create a .csv file containing species name, family/subfamily names, assembly name, assembly accession, data source, and url. Note that all assemblies other than *G. shedaoensis* are deposited GenBank. The *G. shedaoensis* assembly is available from National Genomics Data Center (NGDC) Genome Warehouse (GWH).

Store the .csv file in the "/home/yshin/mendel-nas1/snake_genome_ass/G_ussuriensis_Chromo/synteny/metadata" with the following name:
```sh
synteny_samples_list.csv
```

For the NCBI data download, we can use the "ncbi_datasets" conda env. But, to download data from NGDC, we need to use curl and jq. Download these two commands into the "ncbi_datasets" conda env.
```sh
conda install -n ncbi_datasets -c conda-forge \
    curl jq -y
```

Next, submit the following shell script to Mendel. This script will take the .csv file of assmbly manifest and download the assemblies that will be used in synteny analyses. The script applies several conditions based on where genome assembly, gff, and protein fasta files are available. First, it downloads the genome assembly fasta based on the "genome_url" column. It then downloads the gff file based on RefSeq accession if the annotation is available there. If not, the script will attempt to download the gff file from an external url provided in the "annotation_url" column. Same applies to the protein fasta.
```sh
download_assemblies.sh
```

For *C. adamanteus* let's separately download .gff and protein fasta. We are doing this because access information for these two files is not very visible on NCBI.

First, download the protein fasta:
```sh
cd /home/yshin/mendel-nas1/snake_genome_ass/G_ussuriensis_Chromo/synteny/assemblies_synteny/Crotalus_adamanteus

wget \
    https://ftp.ncbi.nlm.nih.gov/genomes/all/GCA/039/797/435/GCA_039797435.1_Cadamanteus_3dDNAHiC_1.2/GCA_039797435.1_Cadamanteus_3dDNAHiC_1.2_protein.faa.gz
```

Check download:
```sh
ls -lh GCA_039797435.1_Cadamanteus_3dDNAHiC_1.2_protein.faa.gz
gzip -t GCA_039797435.1_Cadamanteus_3dDNAHiC_1.2_protein.faa.gz
zgrep -c '^>' GCA_039797435.1_Cadamanteus_3dDNAHiC_1.2_protein.faa.gz
```

Then give it a standardiezed file name:
```sh
gunzip -c \
    GCA_039797435.1_Cadamanteus_3dDNAHiC_1.2_protein.faa.gz \
    > Crotalus_adamanteus.protein.faa
```

Do the same for .gff:
```sh
# download
wget \
    https://ftp.ncbi.nlm.nih.gov/genomes/all/GCA/039/797/435/GCA_039797435.1_Cadamanteus_3dDNAHiC_1.2/GCA_039797435.1_Cadamanteus_3dDNAHiC_1.2_genomic.gff.gz

# standardize file name 
gunzip -c \
    GCA_039797435.1_Cadamanteus_3dDNAHiC_1.2_genomic.gff.gz \
    > Crotalus_adamanteus.annotation.gff3
```

Then check the number of genes and CDS contained in this file:
```sh
head Crotalus_adamanteus.annotation.gff3

awk -F '\t' '$3=="gene"{n++} END{print "genes:",n}' \
    Crotalus_adamanteus.annotation.gff3

awk -F '\t' '$3=="CDS"{n++} END{print "CDS:",n}' \
    Crotalus_adamanteus.annotation.gff3
```

Also, download gff and protein fasta separately for V. berus and C. aspera, because the assembly download script somehow omitted these files.

For V. berus:
```sh
# from the assemblies_synteny/Vipera_berus dir
# download gff and extract
wget -qO- \
    https://ftp.ncbi.nlm.nih.gov/genomes/all/GCF/964/194/415/GCF_964194415.1_rVipBer3.hap1.1/GCF_964194415.1_rVipBer3.hap1.1_genomic.gff.gz \
    | gunzip -c \
    > Vipera_berus.annotation.gff3  

# download protein fasta
wget -qO- \
    https://ftp.ncbi.nlm.nih.gov/genomes/all/GCF/964/194/415/GCF_964194415.1_rVipBer3.hap1.1/GCF_964194415.1_rVipBer3.hap1.1_protein.faa.gz \
    | gunzip -c \
    > Vipera_berus.protein.faa
```
Then verify downloads:
```sh
ls -lh \
    Vipera_berus.annotation.gff3 \
    Vipera_berus.protein.faa

awk -F '\t' '$3=="gene"{n++} END{print "genes:",n+0}' \
    Vipera_berus.annotation.gff3

grep -c '^>' \
    Vipera_berus.protein.faa
```

Do the same for C. aspera:
```sh
# from the assemblies_synteny/Candoia_aspera dir
# download gff and extract
wget -qO- \
    https://ftp.ncbi.nlm.nih.gov/genomes/all/GCF/035/149/785/GCF_035149785.1_rCanAsp1.hap2/GCF_035149785.1_rCanAsp1.hap2_genomic.gff.gz \
    | gunzip -c \
    > Candoia_aspera.annotation.gff3

# download protein fasta
wget -qO- \
    https://ftp.ncbi.nlm.nih.gov/genomes/all/GCF/035/149/785/GCF_035149785.1_rCanAsp1.hap2/GCF_035149785.1_rCanAsp1.hap2_protein.faa.gz \
    | gunzip -c \
    > Candoia_aspera.protein.faa    
```

Again, verify downloads:
```sh
awk -F '\t' '$3=="gene"{n++} END{print "genes:",n+0}' \
    Candoia_aspera.annotation.gff3

awk -F '\t' '$3=="CDS"{n++} END{print "CDS:",n+0}' \
    Candoia_aspera.annotation.gff3

grep -c '^>' Candoia_aspera.protein.faa
```

### Step 3: Install software
We will create several conda env for handling various steps in the synteny analyses.

##### General genome data handling & qc env
```sh
conda create -n synteny_qc \
    -c conda-forge -c bioconda \
    seqkit \
    samtools \
    bedtools \
    gffread \
    agat \
    compleasm \
    minimap2 \
    mummer4
```

##### `GENESPACE` env
__NOTE:__ OrthoFinder v3 and above are NOT compatible with GENESPACE. The version used here is v2.5.5.
```sh
conda create -n genespace \
    -c conda-forge -c bioconda \
    r-base \
    r-devtools \
    r-remotes \
    r-ggplot2 \
    r-igraph \
    r-dbscan \
    r-r.utils \
    r-data.table \
    bioconductor-biostrings \
    bioconductor-rtracklayer \
    'orthofinder=2.5.5' \
    diamond \
    git \
    make \
    gcc_linux-64 \
    gxx_linux-64
```

Check installation:
```sh
orthofinder --version
diamond version
R --version
```

After this is done, activate this conda env and start R:
```sh
conda activate genespace
R
```
Then install GENESPACE in it:
```R
if (!requireNamespace('devtools', quietly = T))
    install.packages('devtools')

devtools::install_github('jtlovell/GENESPACE')

library(GENESPACE)
citation('GENESPACE')
```

### Step 4: Normalize assembly - annotation sequence IDs
First, check whether sequence names in the GFF exactly match the FASTA headers:
```sh
# from the synteny/assemblies_synteny dir
for dir in */; do

    sp=${dir%/}

    gff="${dir}/${sp}.annotation.gff3"
    fa="${dir}/${sp}.genome.fa"

    echo
    echo "============================================================"
    echo "$sp"
    echo "============================================================"

    if [[ ! -s "$gff" ]]; then
        echo "GFF: MISSING"
        continue
    fi

    if [[ ! -s "$fa" ]]; then
        echo "Genome: MISSING"
        continue
    fi

    echo "--- GFF sequence IDs ---"

    awk -F '\t' '
        $0 !~ /^#/ && NF >= 9 {print $1}
    ' "$gff" \
        | sort -u \
        | head -10

    echo
    echo "--- FASTA sequence IDs ---"

    grep '^>' "$fa" \
        | sed 's/^>//' \
        | cut -d' ' -f1 \
        | head -10

done
```

Before changing anything, let's verify matches between gff IDs and fasta IDs. For cases where both genome and gff files were downloaded directly from GenBank (C. adamanteus. C. aspera, and V. berus), the two IDs should match already.

Verify like this:
```sh
# from the assemblies_synteny dir
for sp in \
    Candoia_aspera \
    Crotalus_adamanteus \
    Vipera_berus
do

    echo
    echo "===== ${sp} ====="

    awk -F '\t' \
        '$0 !~ /^#/ && NF >= 9 {print $1}' \
        "${sp}/${sp}.annotation.gff3" \
        | sort -u \
        > "${sp}/gff_seqids.txt"

    grep '^>' "${sp}/${sp}.genome.fa" \
        | sed 's/^>//' \
        | awk '{print $1}' \
        | sort -u \
        > "${sp}/fasta_seqids.txt"

    echo -n "GFF IDs:   "
    wc -l < "${sp}/gff_seqids.txt"

    echo -n "FASTA IDs: "
    wc -l < "${sp}/fasta_seqids.txt"

    echo "GFF IDs absent from FASTA:"
    comm -23 \
        "${sp}/gff_seqids.txt" \
        "${sp}/fasta_seqids.txt"

done
```

We expect the output to look like:
```sh
===== Candoia_aspera =====
GFF IDs:   149
FASTA IDs: 149
GFF IDs absent from FASTA:

===== Crotalus_adamanteus =====
GFF IDs:   27
FASTA IDs: 27
GFF IDs absent from FASTA:

===== Vipera_berus =====
GFF IDs:   478
FASTA IDs: 478
GFF IDs absent from FASTA:
```

#### Crotalus viridis
Crotalus viridis and Naja naja have slight mismatches between fasta and gff IDs (e.g., Cvir_CM012306.1 and CM012306.1 in C. viridis). For C. viridis, create a corrected GFF:
```sh
awk -F '\t' 'BEGIN{OFS="\t"}
    /^#/ {
        print
        next
    }
    {
        sub(/^Cvir_/, "", $1)
        print
    }
' Crotalus_viridis/Crotalus_viridis.annotation.gff3 \
> Crotalus_viridis/Crotalus_viridis.annotation.seqids_fixed.gff3
```

...and verify the fix:
```sh
awk -F '\t' \
    '$0 !~ /^#/ {print $1}' \
    Crotalus_viridis/Crotalus_viridis.annotation.seqids_fixed.gff3 \
    | sort -u \
    > Crotalus_viridis/gff_fixed_seqids.txt

grep '^>' Crotalus_viridis/Crotalus_viridis.genome.fa \
    | sed 's/^>//' \
    | awk '{print $1}' \
    | sort -u \
    > Crotalus_viridis/fasta_seqids.txt

comm -23 \
    Crotalus_viridis/gff_fixed_seqids.txt \
    Crotalus_viridis/fasta_seqids.txt
```
We expect these chunks to not print anything. Let's also preserve the original gff and promote the fixed gff for downstream use by changing file names:
```sh
mv Crotalus_viridis.annotation.gff3 \
   Crotalus_viridis.annotation.original.gff3

mv Crotalus_viridis.annotation.seqids_fixed.gff3 \
   Crotalus_viridis.annotation.gff3

mkdir fasta_gff_ids_check
mv *.txt *.tsv *.idclean.gff3 *.original.gff3 fasta_gff_ids_check/
```

#### Assemblies downloaded from NGDC
For the assemblies downloaded from NGDC, run the following. cat -A will expose tabs and the complete chromosome labels in the FASTA headers.
```sh
for sp in \
    Argyrophis_diardii \
    Gloydius_shedaoensis \
    Xenopeltis_unicolor
do

    echo
    echo "===== ${sp} ====="

    grep '^>' "${sp}/${sp}.genome.fa" \
        | head -30 \
        | cat -A

done
```

The output will tell us that, for example, Gshe_Chr01 is GWHBWDW00000001.

#### Gloydius shedaoensis
Run this script first to build a seq id mapping directly from fasta headers:
```sh
cd Gloydius_shedaoensis

awk -F '\t' '
    /^>/ {
        acc=$1
        sub(/^>/, "", acc)

        for(i=1;i<=NF;i++) {
            if($i ~ /^OriSeqID=/) {
                orig=$i
                sub(/^OriSeqID=/, "", orig)
                print orig "\t" acc
            }
        }
    }
' Gloydius_shedaoensis.genome.fa \
> seqid_map.tsv
```

Check:
```sh
head seqid_map.tsv
```
....and we should see:
```sh
Gshe_Chr01      GWHBWDU00000001
Gshe_Chr02      GWHBWDU00000002
Gshe_Chr03      GWHBWDU00000003
Gshe_Chr04      GWHBWDU00000004
Gshe_Chr05      GWHBWDU00000005
Gshe_Chr06      GWHBWDU00000006
Gshe_Chr07      GWHBWDU00000007
Gshe_Chr08      GWHBWDU00000008
Gshe_Chr09      GWHBWDU00000009
Gshe_Chr10      GWHBWDU00000010
```

Now verify every GFF seqid has a mapping:
```sh
awk -F '\t' '$0 !~ /^#/ {print $1}' \
    Gloydius_shedaoensis.annotation.gff3 \
    | sort -u \
    > gff_ids.txt

cut -f1 seqid_map.tsv | sort -u > mapped_ids.txt

comm -23 gff_ids.txt mapped_ids.txt
```

Here, no output is a good sign. But the last chunk will print something like: 
```sh
Gshe_Contig5_ERROPOS18435237+
```

This name is suspicious. Let's run a series of validation steps:
```sh
# check whether the assembly contains Gshe_Contig5
grep -F 'OriSeqID=Gshe_Contig5' Gloydius_shedaoensis.genome.fa
grep -F $'Gshe_Contig5\t' seqid_map.tsv

# inspect every GFF record using the weird ID
grep -n -F 'Gshe_Contig5_ERROPOS18435237+' \
    Gloydius_shedaoensis.annotation.gff3
```

This will show that the assembly actually contains a contig named Gshe_Contig5_ERROPOS18435237 which maps to GWHBWDU00000198. gff file is instead calling the same sequence Gshe_Contig5_ERROPOS18435237+

First, strip the trailing plus sign and create a gff file with cleaned id:
```sh
sed 's/^Gshe_Contig5_ERROPOS18435237+/Gshe_Contig5_ERROPOS18435237/' \
    Gloydius_shedaoensis.annotation.gff3 \
    > Gloydius_shedaoensis.annotation.idclean.gff3
```

Now confirm that all original GFF IDs can be mapped. We want no output:
```sh
awk -F '\t' '$0 !~ /^#/ {print $1}' \
    Gloydius_shedaoensis.annotation.idclean.gff3 \
    | sort -u \
    > gff_ids_clean.txt

cut -f1 seqid_map.tsv | sort -u > mapped_ids.txt

comm -23 gff_ids_clean.txt mapped_ids.txt
```

The empty output from the last chunk is especially informative, It means that means every sequence ID used by the cleaned G. shedaoensis gff now has a corresponding entry in the FASTA-derived mapping.

Now, convert the cleaned gff from the original Gshe_* names to the GWH accession names:
```sh
awk -F '\t' 'BEGIN{OFS="\t"}

    NR==FNR {
        map[$1]=$2
        next
    }

    /^#/ {
        print
        next
    }

    {
        if(!($1 in map)) {
            print "ERROR: unmapped sequence ID: " $1 > "/dev/stderr"
            exit 1
        }

        $1=map[$1]
        print
    }

' seqid_map.tsv \
  Gloydius_shedaoensis.annotation.idclean.gff3 \
> Gloydius_shedaoensis.annotation.seqids_fixed.gff3
```

Then run the final compatibility check against the actual genome fasta:
```sh
awk -F '\t' '$0 !~ /^#/ {print $1}' \
    Gloydius_shedaoensis.annotation.seqids_fixed.gff3 \
    | sort -u \
    > fixed_gff_ids.txt

grep '^>' Gloydius_shedaoensis.genome.fa \
    | sed 's/^>//' \
    | awk '{print $1}' \
    | sort -u \
    > fasta_ids.txt

comm -23 fixed_gff_ids.txt fasta_ids.txt
```
Again, we want no output.

Let's preserve the original and promote the fixed file for downstream use by changing the file names:
```sh
mv Gloydius_shedaoensis.annotation.gff3 \
   Gloydius_shedaoensis.annotation.original.gff3

mv Gloydius_shedaoensis.annotation.seqids_fixed.gff3 \
   Gloydius_shedaoensis.annotation.gff3

mkdir fasta_gff_ids_check
mv *.txt *.tsv *.idclean.gff3 *.original.gff3 fasta_gff_ids_check/
```

#### Xenopeltis unicolor
The id fix for this species is straightforward because the original sequence names are preserved in OriSeqID=.

First, build the original seq name - GWH accession mapping:
```sh
awk -F '\t' '
    /^>/ {
        acc=$1
        sub(/^>/, "", acc)

        for(i=1;i<=NF;i++) {
            if($i ~ /^OriSeqID=/) {
                orig=$i
                sub(/^OriSeqID=/, "", orig)
                print orig "\t" acc
            }
        }
    }
' Xenopeltis_unicolor.genome.fa \
> seqid_map.tsv
```

Check the output. We can see that the mapping is clean, with chromosome scale contigs clearly labeled.
```sh
head -30 seqid_map.tsv
```

Now, run this:
```sh
awk -F '\t' '$0 !~ /^#/ {print $1}' \
    Xenopeltis_unicolor.annotation.gff3 \
    | sort -u \
    > gff_ids.txt

cut -f1 seqid_map.tsv \
    | sort -u \
    > mapped_ids.txt

comm -23 gff_ids.txt mapped_ids.txt
```

The last chunk will print this:
```sh
Xuni_Chr01
Xuni_Chr02
Xuni_Chr03
Xuni_Chr04
Xuni_Chr05
Xuni_Chr06
Xuni_Chr07
Xuni_Chr08
Xuni_Chr09
Xuni_Chr10
Xuni_Chr11
Xuni_Chr12
Xuni_Chr13
Xuni_Chr14
Xuni_Chr15
Xuni_Chr16
Xuni_Chr17
Xuni_Chr18
```

This is a simple, clean naming mismatch. The fasta ID is using Xhai, whereas gff ID is using Xuni. Let's check whether changing Xuni to Xhai resolves every remaining gff sequence ID.
```sh
awk -F '\t' '$0 !~ /^#/ {
    x=$1
    sub(/^Xuni_/, "Xhai_", x)
    print x
}' Xenopeltis_unicolor.annotation.gff3 \
    | sort -u \
    > gff_ids_transformed.txt

comm -23 gff_ids_transformed.txt mapped_ids.txt
```

This will not print any outputs, which means that the prefix difference is the entire problem.

Now, create an intermediate cleaned gff:
```sh
awk -F '\t' 'BEGIN{OFS="\t"}
    /^#/ {
        print
        next
    }
    {
        sub(/^Xuni_/, "Xhai_", $1)
        print
    }
' Xenopeltis_unicolor.annotation.gff3 \
> Xenopeltis_unicolor.annotation.idclean.gff3
```

Then convert all those original names to the actual GWH accessions:
```sh
awk -F '\t' 'BEGIN{OFS="\t"}

    NR==FNR {
        map[$1]=$2
        next
    }

    /^#/ {
        print
        next
    }

    {
        if(!($1 in map)) {
            print "ERROR: unmapped sequence ID: " $1 > "/dev/stderr"
            exit 1
        }

        $1=map[$1]
        print
    }

' seqid_map.tsv \
  Xenopeltis_unicolor.annotation.idclean.gff3 \
> Xenopeltis_unicolor.annotation.seqids_fixed.gff3
```

Now, convert filenames for downstream use:
```sh
mv Xenopeltis_unicolor.annotation.gff3 \
   Xenopeltis_unicolor.annotation.original.gff3

mv Xenopeltis_unicolor.annotation.seqids_fixed.gff3 \
   Xenopeltis_unicolor.annotation.gff3

mkdir fasta_gff_ids_check
mv *.txt *.tsv *.idclean.gff3 *.original.gff3 fasta_gff_ids_check/
```

#### Argyrophis diardii
Resolve in the same way as above.

#### Bothrops insularis
For this species, before trying to map gff Binsu_* chromosome names to fasta CM1480*.1, let's check the NCBI sequence report:
```sh
# inspect one record
head -1 $(find . -name 'sequence_report.jsonl' | head -1) | jq .

# show full fasta header
grep '^>' Bothrops_insularis.genome.fa \
    | head -25 \
    | cat -A
```
The FASTA headers already expose the chromosome identities, and the numbering strongly suggests the published Binsu_* aliases correspond directly to those chromosomes such that:
```sh
Binsu_ma-1  -> CM148030.1   chromosome 1
Binsu_ma-2  -> CM148031.1   chromosome 2
Binsu_ma-3  -> CM148032.1   chromosome 3
Binsu_ma-4  -> CM148033.1   chromosome 4
Binsu_ma-5  -> CM148034.1   chromosome 5
Binsu_ma-6  -> CM148035.1   chromosome 6
Binsu_ma-7  -> CM148036.1   chromosome 7

Binsu_mi-1  -> CM148037.1   chromosome 9
Binsu_mi-2  -> CM148038.1   chromosome 10
...
Binsu_mi-10 -> CM148046.1   chromosome 18

Binsu_Z     -> CM148047.1   chromosome Z
```

Now, let's get every sequence ID in the gff and its maximum feature coordinate:
```sh
awk -F '\t' '
    $0 !~ /^#/ && NF >= 5 {
        if($5 > max[$1])
            max[$1]=$5
    }
    END {
        for(x in max)
            print x, max[x]
    }
' Bothrops_insularis.annotation.gff3 \
| sort -V
```

Also get the chromosome accessions and lengths from the fasta:
```sh
samtools faidx Bothrops_insularis.genome.fa

awk '
    NR <= 18 {
        print $1, $2
    }
' Bothrops_insularis.genome.fa.fai
```

The outputs are enough to confidently resolve naming discrepencies.
```sh
GFF             max feature    FASTA accession    FASTA length
Binsu_ma-1      352151586      CM148030.1         352152128
Binsu_ma-2      279938784      CM148031.1         279938784
Binsu_ma-3      206955912      CM148032.1         206955912
Binsu_ma-4      122534957      CM148033.1         122534993
Binsu_ma-5      100144331      CM148034.1         100144331
Binsu_ma-6       88848289      CM148035.1          88848289
Binsu_ma-7       82184342      CM148036.1          82184716

Binsu_mi-1       24375632      CM148037.1          24375633
Binsu_mi-2       22207381      CM148038.1          22207440
Binsu_mi-3       19746646      CM148039.1          19746646
Binsu_mi-4       18317824      CM148040.1          18318580
Binsu_mi-5       17755719      CM148041.1          17755719
Binsu_mi-6       17602135      CM148042.1          17602211
Binsu_mi-7       14071518      CM148043.1          14071536
Binsu_mi-8       13870028      CM148044.1          13870031
Binsu_mi-9       13660605      CM148045.1          13662181
Binsu_mi-10      11461905      CM148046.1          11461905

Binsu_Z         138394576      CM148047.1         138394576
```

Directly create the mapping file:
```sh
printf "Binsu_ma-1\tCM148030.1\n\
Binsu_ma-2\tCM148031.1\n\
Binsu_ma-3\tCM148032.1\n\
Binsu_ma-4\tCM148033.1\n\
Binsu_ma-5\tCM148034.1\n\
Binsu_ma-6\tCM148035.1\n\
Binsu_ma-7\tCM148036.1\n\
Binsu_mi-1\tCM148037.1\n\
Binsu_mi-2\tCM148038.1\n\
Binsu_mi-3\tCM148039.1\n\
Binsu_mi-4\tCM148040.1\n\
Binsu_mi-5\tCM148041.1\n\
Binsu_mi-6\tCM148042.1\n\
Binsu_mi-7\tCM148043.1\n\
Binsu_mi-8\tCM148044.1\n\
Binsu_mi-9\tCM148045.1\n\
Binsu_mi-10\tCM148046.1\n\
Binsu_Z\tCM148047.1\n" > seqid_map.tsv
```

... and verify the script below prints nothing.
```sh
awk -F '\t' '$0 !~ /^#/ {print $1}' \
    Bothrops_insularis.annotation.gff3 \
    | sort -u \
    > gff_ids.txt

cut -f1 seqid_map.tsv | sort -u > mapped_ids.txt

comm -23 gff_ids.txt mapped_ids.txt
```

Now, create fixed gff:
```sh
awk -F '\t' 'BEGIN{OFS="\t"}

    NR==FNR {
        map[$1]=$2
        next
    }

    /^#/ {
        print
        next
    }

    {
        if(!($1 in map)) {
            print "ERROR: unmapped sequence ID: " $1 > "/dev/stderr"
            exit 1
        }

        $1=map[$1]
        print
    }

' seqid_map.tsv \
  Bothrops_insularis.annotation.gff3 \
> Bothrops_insularis.annotation.seqids_fixed.gff3
```

Change file names:
```sh
mv Bothrops_insularis.annotation.gff3 \
   Bothrops_insularis.annotation.original.gff3

mv Bothrops_insularis.annotation.seqids_fixed.gff3 \
   Bothrops_insularis.annotation.gff3

mkdir fasta_gff_ids_check
mv *.txt *.tsv *.original.gff3 fasta_gff_ids_check/
```

#### Cerastes gasperettii
Use the same strategy as Bothrops.

#### Elaphe schrenckii
Same deal as above.

### Step 5: Convert annotations into protein fasta
Some comparison taxa had protein fasta already downloaded alongside the genome fasta and annotation. However, some species only had genome fasta and annotation files. Run the slurm script below. This script will look for annotation files in the order GFF3 - GFF - GTF, and either generate the protein fasta or reuse it if it already existed.
```sh
synteny_prep_protein.sh
```

### Step 6: Prepare `GENESPACE` inputs
Some assemblies already only have chromosome-scale sequences, whereas some contain numerous unplaced scaffolds. Therefore, let's generate a chromosome manifest file to make input prep easier. Run the Python script below:
```sh
# activate conda env
conda activate genespace

# set output path
GS='/home/yshin/mendel-nas1/snake_genome_ass/G_ussuriensis_Chromo/synteny/GENESPACE'

# run script
python \
    /home/yshin/mendel-nas1/snake_genome_ass/G_ussuriensis_Chromo/scripts/Python/genespace_make_chr_map.py \
    | tee "${GS}/QC/chromosome_manifest.log"
```
This script will build a chromosome manifest for GENESPACE by identifying bona fide chromosome pseudomolecules, matching them to the sequence IDs used in each annotation, standardizing chromosome names (chr1, chr2, chrZ, chrW), and recording explicit Z/W status where available. It excludes unplaced/unlocalized scaffolds from the manifest and performs QC for unmatched or duplicated chromosome mappings. The output from this script is then used to build the final chromosome-only GENESPACE inputs.

Now, let's prepare input files for running GENESPACE. Run the Python script below. This script will convert the full annotation/protein resources into the final chromosome-only, longest-isoform GENESPACE input set.
```sh
# activate conda env
conda activate genespace

# set output path
GS='/home/yshin/mendel-nas1/snake_genome_ass/G_ussuriensis_Chromo/synteny/GENESPACE'

# run
python \
    /home/yshin/mendel-nas1/snake_genome_ass/G_ussuriensis_Chromo/scripts/Python/genespace_make_inputs.py \
    | tee "${GS}/QC/genespace_build_chr_inputs.log"
```
In more detail, this script does the following:
1) Reads the chromosome manifest (chromosome_manifest.tsv) and uses it as a list of valid    
   chromosome-scale pseudomolecules
2) Keeps only the 11 intended species and excludes Crotalus viridis
3) Loads each species’ source annotation and protein FASTA
4) Parses GFF3/GTF annotations to recover:
    - gene coordinates,
    - transcript coordinates,
    - transcript - gene relationships,
    - protein_id - transcript relationships
    - Maps every protein FASTA record back to its biological gene/locus using either: FASTA  ID = transcript ID, or FASTA ID = annotation protein_id
    - Groups all protein isoforms belonging to the same gene/locus
    - Selects the longest protein isoform per gene/locus as the representative protein.
    - Replaces . characters in protein sequences with X so DIAMOND can process them; leaves U unchanged
    - Filters representative loci to chromosome-scale sequences only and removes: unplaced/unlocalized scaffolds and contigs, explicitly annotated W chromosomes. But it will retain Z chromosomes and numerically labelled chromosomes whose sex-chromosome status is still unresolved
    - Converts source chromosome IDs to standardized names such as: chr1, chr2, ..., chrZ
    - Writes a GENESPACE BED file for each species
    - Writes a representative peptide FASTA containing one protein per retained gene:
    - Renames peptide FASTA headers to the gene/locus ID so that: BED column 4 = peptide FASTA ID
    - Writes a mapping table recording the selected representative isoform, original protein/transcript ID, chromosome, coordinates, protein length, and number of isoforms
    - Performs QC checks for: duplicate locus IDs, surviving explicit W chromosomes, BED/peptide count mismatches, BED/peptide ID mismatches, invalid protein characters, unmapped or ambiguous protein mappings
    - Writes a final per-species summary

### Step 7: Run `GENESPACE`
First, let's check whether the required packages are installed:
```sh
conda activate genespace

command -v Rscript
command -v orthofinder
command -v diamond
command -v MCScanX_h

Rscript -e 'cat("GENESPACE ", as.character(packageVersion("GENESPACE")), "\n")'
```

This will show that MCScanX_h is not installed. Let's install it in the genespace conda env:
```sh
conda install -c conda-forge -c bioconda mcscanx
command -v MCScanX_h
MCScanX_h 2>&1 | head
```

After this, create an R script to run GENESPACE:
```r
# ============================================================
# GENESPACE macrosynteny analysis
#
# 11 snake genomes
#
# Input preparation:
#   - one longest representative protein per biological locus
#   - chromosome-scale pseudomolecules only
#   - unplaced/unlocalized sequences excluded
#   - explicitly identified W chromosomes excluded
#   - Z chromosomes retained
#   - numerically labelled potential sex chromosomes retained
#
# NOTE:
#   Crotalus viridis excluded pending annotation cleanup
#
# This script is run on AMNH Mendel HPC
# ============================================================


# ------------------------------------------------------------
# clean R environment
# ------------------------------------------------------------

rm(list = ls(all.names = T))
gc()


# ------------------------------------------------------------
# load GENESPACE
# ------------------------------------------------------------

library(GENESPACE)


# ------------------------------------------------------------
# working directory
# ------------------------------------------------------------

wd <- '/home/yshin/mendel-nas1/snake_genome_ass/G_ussuriensis_Chromo/synteny/GENESPACE'


# ------------------------------------------------------------
# genomes
#
# Order is approximately phylogenetic for convenient plotting.
#
# Crotalus_viridis is deliberately excluded because its
# annotation contains extensive duplicated GeneWise models
# requiring separate cleanup.
# ------------------------------------------------------------

genomeIDs <- c('Argyrophis_diardii',
               'Xenopeltis_unicolor',
               'Candoia_aspera',
               'Elaphe_schrenckii',
               'Naja_naja',
               'Cerastes_gasperettii',
               'Vipera_berus',
               'Bothrops_insularis',
               'Crotalus_adamanteus',
               'Gloydius_shedaoensis',
               'Gloydius_ussuriensis')


# ------------------------------------------------------------
# computational resources
# ------------------------------------------------------------

nCores <- as.integer(Sys.getenv('SLURM_CPUS_PER_TASK', unset = '48'))


# ------------------------------------------------------------
# paths to external software
# ------------------------------------------------------------

path2orthofinder <- '/home/yshin/mendel-nas1/miniconda3/envs/genespace/bin/orthofinder'
path2diamond <- '/home/yshin/mendel-nas1/miniconda3/envs/genespace/bin/diamond'

# GENESPACE expects the directory containing MCScanX_h
path2mcscanx <- '/home/yshin/mendel-nas1/miniconda3/envs/genespace/bin'


# ------------------------------------------------------------
# output file names
#
# Distinguish this chromosome-only run from earlier
# exploratory GENESPACE analyses.
# ------------------------------------------------------------

parameterFile <- file.path(wd, 'GENESPACE_parameters_11snake_chrOnly.rds')
resultFile <- file.path(wd, 'GENESPACE_results_11snake_chrOnly.rds')
sessionFile <- file.path(wd, 'GENESPACE_sessionInfo_11snake_chrOnly.txt')


# ============================================================
# print run information
# ============================================================

cat('\n')
cat('============================================================\n')
cat('GENESPACE genome macrosynteny analysis\n')
cat('============================================================\n')

cat('GENESPACE version: ', as.character(packageVersion('GENESPACE')), '\n', sep = '')
cat('Working directory: ', wd, '\n', sep = '')

cat('Cores: ', nCores, '\n', sep = '')
cat('\nGenome IDs:\n')
print(genomeIDs)

cat('\nExternal software:\n')

cat('OrthoFinder: ', path2orthofinder, '\n', sep = '')
cat('DIAMOND:     ', path2diamond, '\n', sep = '')
cat('MCScanX dir: ', path2mcscanx, '\n', sep = '')


# ============================================================
# basic safeguards
# ============================================================

if (length(genomeIDs) != 11) {
  stop(paste('Expected 11 genomes, found', length(genomeIDs)))
}

if (anyDuplicated(genomeIDs)) {
  stop('Duplicate genome IDs found in genomeIDs.')
}

if ('Crotalus_viridis' %in% genomeIDs) {
  stop('Crotalus_viridis should not be included in this run.')
}

if (!dir.exists(wd)) {
  stop(paste('Working directory does not exist:', wd))
}


# ============================================================
# check external programs
# ============================================================

if (!file.exists(path2orthofinder)) {
  stop(paste('OrthoFinder executable not found:', path2orthofinder))
}

if (!file.exists(path2diamond)) {
  stop(paste('DIAMOND executable not found:', path2diamond))
}


mcscanxExecutable <- file.path(path2mcscanx, 'MCScanX_h')

if (!file.exists(mcscanxExecutable)) {
  stop(paste('MCScanX_h executable not found:', mcscanxExecutable))
}

cat('\nPASS: external software paths found.\n')


# ============================================================
# check required GENESPACE input files
# ============================================================

bedFiles <- file.path(wd, 'bed', paste0(genomeIDs, '.bed'))
pepFiles <- file.path(wd, 'peptide', paste0(genomeIDs, '.fa'))

missingBeds <- bedFiles[!file.exists(bedFiles)]
missingPeptides <- pepFiles[!file.exists(pepFiles)]


if (length(missingBeds) > 0) {
  stop(paste('Missing BED files:\n', paste(missingBeds, collapse = '\n')))
}


if (length(missingPeptides) > 0) {
  stop(paste('Missing peptide files:\n', paste(missingPeptides, collapse = '\n')))
}

cat('PASS: all 11 BED and peptide files found.\n')


# ============================================================
# check BED files
# ============================================================

bedData <- lapply(bedFiles, function(x) {
                    read.delim(x, header = F, stringsAsFactors = F, sep = '\t')
                    })

names(bedData) <- genomeIDs


# ------------------------------------------------------------
# BED files must contain exactly four columns
# ------------------------------------------------------------

badBedColumns <- names(bedData)[vapply(bedData, ncol, integer(1)) != 4]

if (length(badBedColumns) > 0) {
  stop(paste('BED files do not contain exactly four columns:',
             paste(badBedColumns, collapse = ', ')))
}

cat('PASS: all BED files contain four columns.\n')


# ============================================================
# verify explicit W chromosomes are absent
# ============================================================

wCheck <- vapply(bedData,
                 function(x) {
                   any(x[[1]] == 'chrW')
                   },
                 logical(1))


if (any(wCheck)) {
  
  stop(paste('Explicit chrW found in BED file(s):', 
             paste(names(wCheck)[wCheck], collapse = ', ')))
}

cat('PASS: no explicitly labelled chrW remains in BED files.\n')


# ============================================================
# report chromosome counts and locus counts
# ============================================================

cat('\n')
cat('============================================================\n')
cat('GENESPACE INPUT SUMMARY\n')
cat('============================================================\n')

for (species in genomeIDs) {
  
  dat <- bedData[[species]]
  chromosomeCount <- length(unique(dat[[1]]))
  locusCount <- nrow(dat)
  
  cat(sprintf('%-25s chromosomes=%2d  loci=%6d\n', species, chromosomeCount, locusCount))
}


# ============================================================
# initialize GENESPACE
#
# ploidy = 1:
#   each genome assembly represents one haploid chromosome
#   complement for the purposes of GENESPACE.
#
# useHOGs = T:
#   use hierarchical orthogroups generated by OrthoFinder.
#
# orthofinderInBlk = F:
#   run OrthoFinder normally rather than using GENESPACE
#   syntenic blocks to constrain OrthoFinder.
#
# onlySameChrs = F:
#   do NOT restrict synteny searches to chromosomes carrying
#   the same chromosome label. This is important because the
#   source chromosome numbers are not being treated as
#   pre-assigned homologous chromosomes across species.
#
# dotplots = 'check':
#   generate diagnostic dotplots where practical.
#
# Other GENESPACE synteny parameters remain at defaults.
# ============================================================

gpar <- init_genespace(wd = wd,
                       genomeIDs = genomeIDs,
                       ploidy = 1,
                       path2orthofinder = path2orthofinder,
                       path2diamond = path2diamond,
                       path2mcscanx = path2mcscanx,
                       orthofinderInBlk = F,
                       useHOGs = T,
                       onlySameChrs = F,
                       nCores = nCores,
                       dotplots = 'check')


# ============================================================
# save initialization parameters
# ============================================================

saveRDS(gpar, parameterFile)

cat('\n')
cat('============================================================\n')
cat('GENESPACE initialization passed\n')
cat('============================================================\n')

cat('Parameters saved to:\n', parameterFile, '\n', sep = '')


# ============================================================
# save session information before long analysis
# ============================================================

writeLines(capture.output(sessionInfo()), sessionFile)


# ============================================================
# run complete GENESPACE pipeline
# ============================================================

cat('\n')
cat('============================================================\n')
cat('STARTING GENESPACE PIPELINE\n')
cat('============================================================\n\n')


out <- run_genespace(gsParam = gpar)


# ============================================================
# save final GENESPACE object
# ============================================================

saveRDS(out, resultFile)


# ============================================================
# update session information
# ============================================================

writeLines(capture.output(sessionInfo()), sessionFile)


# ============================================================
# final report
# ============================================================

cat('\n')
cat('============================================================\n')
cat('GENESPACE RUN COMPLETED\n')
cat('============================================================\n')

cat('Final GENESPACE object:\n', resultFile, '\n', sep = '')
cat('Session information:\n', sessionFile, '\n', sep = '')

cat('\n')
```

Run this script as a SLURM job:
```sh
#!/bin/bash
#SBATCH --job-name=genespace
#SBATCH --nodes=1
#SBATCH --partition=bigmem
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=16
#SBATCH --mem=500G
#SBATCH --time=168:00:00
#SBATCH --mail-type=ALL
#SBATCH --mail-user=yshin@amnh.org
#SBATCH --output=/home/yshin/mendel-nas1/snake_genome_ass/G_ussuriensis_Chromo/scripts/outfiles/slurm-%x_%j.out
#SBATCH --error=/home/yshin/mendel-nas1/snake_genome_ass/G_ussuriensis_Chromo/scripts/outfiles/slurm-%x_%j.err


# ============================================================
# GENESPACE macrosynteny
# 11 snake genomes
# ============================================================

# activate conda environment
source /home/yshin/mendel-nas1/miniconda3/etc/profile.d/conda.sh
conda activate genespace

set -euo pipefail

# set path
GS="/home/yshin/mendel-nas1/snake_genome_ass/G_ussuriensis_Chromo/synteny/GENESPACE"
cd "${GS}"

# print helpful information
echo "============================================================"
echo "GENESPACE genome macrosynteny"
echo "============================================================"
echo "Date:   $(date)"
echo "Node:   $(hostname)"
echo "Job ID: ${SLURM_JOB_ID}"
echo "CPUs:   ${SLURM_CPUS_PER_TASK}"
echo


# ------------------------------------------------------------
# software
# ------------------------------------------------------------

echo "===== SOFTWARE ====="

echo "Rscript:"
command -v Rscript

echo "OrthoFinder:"
command -v orthofinder

echo "DIAMOND:"
command -v diamond

echo "MCScanX_h:"
command -v MCScanX_h

echo

Rscript -e '
cat(
    "GENESPACE ",
    as.character(packageVersion("GENESPACE")),
    "\n"
)
'


# ------------------------------------------------------------
# input summary
# ------------------------------------------------------------

echo
echo "===== INPUT FILES ====="

for sp in \
    Argyrophis_diardii \
    Xenopeltis_unicolor \
    Candoia_aspera \
    Elaphe_schrenckii \
    Naja_naja \
    Cerastes_gasperettii \
    Vipera_berus \
    Bothrops_insularis \
    Crotalus_adamanteus \
    Gloydius_shedaoensis \
    Gloydius_ussuriensis
do

    bed="${GS}/bed/${sp}.bed"
    pep="${GS}/peptide/${sp}.fa"

    if [[ ! -s "${bed}" ]]; then
        echo "ERROR: missing BED: ${bed}"
        exit 1
    fi

    if [[ ! -s "${pep}" ]]; then
        echo "ERROR: missing peptide FASTA: ${pep}"
        exit 1
    fi

    nbed=$(wc -l < "${bed}")
    npep=$(grep -c '^>' "${pep}")

    echo -e "${sp}\tBED=${nbed}\tproteins=${npep}"

done


# ------------------------------------------------------------
# run
# ------------------------------------------------------------

echo "============================================================"
echo "STARTING GENESPACE"
echo "============================================================"

Rscript \
    "/home/yshin/mendel-nas1/snake_genome_ass/G_ussuriensis_Chromo/scripts/R/genespace.R"


echo
echo "============================================================"
echo "GENESPACE FINISHED"
echo "Date: $(date)"
echo "============================================================"
```
### Step 8: Customize riparian plot
```r
# ============================================================
# Curate GENESPACE macrosynteny figure
#
# Reference:
#   Gloydius ussuriensis
#
# Display:
#   - chromosome labels for all species
#   - chromosome order = Macro -> Z -> Micro
#   - chromosome bars = light grey
#   - thicker chromosome bars
#   - extra-large species labels
#   - extra-large chromosome labels
#   - chromosome widths scaled by representative gene order
#   - Naja naja microchromosomes shown as numbers only
#   - selected chromosomes inverted for cleaner visualization
#   - asterisks added by GENESPACE to inverted chromosomes removed
#   - "5000 genes" above scale bar
#   - scale description to LEFT of scale bar
#
# This script replots a completed GENESPACE run.
# It does NOT rerun GENESPACE.
# ============================================================


# ------------------------------------------------------------
# clean workspace
# ------------------------------------------------------------

rm(list = ls(all.names = T))
gc()


# ------------------------------------------------------------
# load packages
# ------------------------------------------------------------

library(GENESPACE)
library(data.table)
library(ggplot2)


# ------------------------------------------------------------
# paths
# ------------------------------------------------------------

gs_dir <- '/home/yshin/Gloydius_ussuriensis_genome_assembly/R/Rdata/synteny'
out_dir <- 'Rplots'


# ------------------------------------------------------------
# input files
# ------------------------------------------------------------

gs_rds <- file.path(gs_dir, 'GENESPACE_results_11snake_chrOnly.rds')
phased_blocks <- file.path(gs_dir, 'Gloydius_ussuriensis_phasedBlks.csv')
comb_bed <- file.path(gs_dir, 'combBed.txt')


req_files <- c(gs_rds, phased_blocks, comb_bed)

if (!all(file.exists(req_files))) {
  stop(paste0('Missing input file(s):\n',paste(req_files[!file.exists(req_files)], collapse = '\n')))
}


# ------------------------------------------------------------
# load GENESPACE objects
# ------------------------------------------------------------

gs <- readRDS(gs_rds)
blks <- fread(phased_blocks)


# redirect internal paths to local files
gs$paths$results <- gs_dir
gs$paths$riparian <- gs_dir


# ============================================================
# helper functions
# ============================================================

is_w_chr <- function(x) {
  grepl('(^|_)chrW$|(^|_)W$', x, ignore.case = T)
}

get_chr_num <- function(x) {
  suppressWarnings(as.integer(sub('^.*chr', '', x, ignore.case = T)))
}


# ------------------------------------------------------------
# safety check: explicit W absent
# ------------------------------------------------------------

if (any(is_w_chr(blks$refChr), na.rm = T)) {
  stop('Explicit W chromosome detected in phased block data.')
}


# ============================================================
# genome order
#
# first = bottom
# last  = top
# ============================================================

genomeIDs <- c('Argyrophis_diardii',
               'Xenopeltis_unicolor',
               'Candoia_aspera',
               'Elaphe_schrenckii',
               'Naja_naja',
               'Cerastes_gasperettii',
               'Vipera_berus',
               'Bothrops_insularis',
               'Crotalus_adamanteus',
               'Gloydius_shedaoensis',
               'Gloydius_ussuriensis')


# ------------------------------------------------------------
# verify genomes present
# ------------------------------------------------------------

block_genomes <- unique(c(blks$genome1, blks$genome2))
missing_genomes <- setdiff(genomeIDs, block_genomes)


if (length(missing_genomes) > 0) {
  stop(paste('These genomes are absent from phased blocks:',
             paste(missing_genomes, collapse = ', ')))
}


# ============================================================
# reference chromosome order
#
# Macro -> Z -> Micro
# ============================================================

ref_chrs <- unique(blks[refGenome == 'Gloydius_ussuriensis', refChr])
ref_chrs <- ref_chrs[!is.na(ref_chrs)]


# ------------------------------------------------------------
# macrochromosomes
# ------------------------------------------------------------

macro_chrs <- ref_chrs[grepl('(^|_)chr[1-7]$', ref_chrs, ignore.case = T)]
macro_chrs <- macro_chrs[order(get_chr_num(macro_chrs))]


# ------------------------------------------------------------
# Z chromosome
# ------------------------------------------------------------

z_chr <- ref_chrs[grepl('(^|_)chrZ$', ref_chrs, ignore.case = T)]


# ------------------------------------------------------------
# microchromosomes
# ------------------------------------------------------------

micro_chrs <- ref_chrs[grepl('(^|_)chr(9|1[0-8])$', ref_chrs, ignore.case = T)]
micro_chrs <- micro_chrs[order(get_chr_num(micro_chrs))]


# ------------------------------------------------------------
# final reference chromosome order
# ------------------------------------------------------------

ref_chr_order <- c(macro_chrs, z_chr, micro_chrs)

if (!setequal(ref_chr_order, ref_chrs)) {
  stop('Reference chromosome classification is incomplete.')
}


# ============================================================
# chromosome label function
# ============================================================

chr_lab_fun <- function(x) {
  y <- x
  
  y <- sub('^.*_chr', 'chr', y, ignore.case = T)
  y <- gsub('^chromosome', 'chr', y, ignore.case = T)
  y <- gsub('^scaffold', '', y, ignore.case = T)
  y <- gsub('^scaf', '', y, ignore.case = T)
  y <- gsub('^lg', '', y, ignore.case = T)
  y <- gsub('^chr', '', y, ignore.case = T)
  
  
  # Naja microchromosomes:
  # MIC_1 -> 1
  # MIC_10 -> 10
  
  y <- gsub('^MIC[_\\.:-]*', '', y, ignore.case = T)
  y <- gsub('^0+', '', y)
  
  ifelse(y == '', x, toupper(y))
}


# ============================================================
# selected chromosomes to invert
# ============================================================

invertTheseChrs <- data.frame(
  genome = c(
    
    # Argyrophis diardii
    'Argyrophis_diardii',
    'Argyrophis_diardii',
    'Argyrophis_diardii',
    'Argyrophis_diardii',
    'Argyrophis_diardii',
    'Argyrophis_diardii',
    'Argyrophis_diardii',
    'Argyrophis_diardii',
    'Argyrophis_diardii',
    'Argyrophis_diardii',
    'Argyrophis_diardii',
    
    # Bothrops insularis
    'Bothrops_insularis',
    'Bothrops_insularis',
    'Bothrops_insularis',
    'Bothrops_insularis',
    'Bothrops_insularis',
    'Bothrops_insularis',
    'Bothrops_insularis',
    
    # Candoia aspera
    'Candoia_aspera',
    'Candoia_aspera',
    'Candoia_aspera',
    'Candoia_aspera',
    'Candoia_aspera',
    'Candoia_aspera',
    
    # Cerastes gasperettii
    'Cerastes_gasperettii',
    'Cerastes_gasperettii',
    'Cerastes_gasperettii',
    
    # Crotalus adamanteus
    'Crotalus_adamanteus',
    'Crotalus_adamanteus',
    'Crotalus_adamanteus',
    'Crotalus_adamanteus',
    'Crotalus_adamanteus',
    'Crotalus_adamanteus',
    'Crotalus_adamanteus',
    
    # Elaphe schrenckii
    'Elaphe_schrenckii',
    'Elaphe_schrenckii',
    'Elaphe_schrenckii',
    'Elaphe_schrenckii',
    'Elaphe_schrenckii',
    'Elaphe_schrenckii',
    'Elaphe_schrenckii',
    'Elaphe_schrenckii',
    
    # Gloydius ussuriensis
    'Gloydius_ussuriensis',
    'Gloydius_ussuriensis',
    'Gloydius_ussuriensis',
    'Gloydius_ussuriensis',
    'Gloydius_ussuriensis',
    'Gloydius_ussuriensis',
    'Gloydius_ussuriensis',
    'Gloydius_ussuriensis',
    
    # Gloydius shedaoensis
    'Gloydius_shedaoensis',
    'Gloydius_shedaoensis',
    
    # Naja naja
    'Naja_naja',
    'Naja_naja',
    'Naja_naja',
    
    # Vipera berus
    'Vipera_berus',
    'Vipera_berus',
    'Vipera_berus',
    'Vipera_berus',
    'Vipera_berus',
    'Vipera_berus',
    'Vipera_berus',
    'Vipera_berus',
    
    # Xenopeltis unicolor
    'Xenopeltis_unicolor',
    'Xenopeltis_unicolor',
    'Xenopeltis_unicolor'
    
  ),
  
  chr = c(
    
    # Argyrophis diardii
    'chr1',
    'chr3',
    'chr4',
    'chr5',
    'chr7',
    'chr8',
    'chr9',
    'chr12',
    'chr14',
    'chr16',
    'chr17',
    
    # Bothrops insularis
    'chr1',
    'chr2',
    'chr7',
    'chr9',
    'chr12',
    'chr13',
    'chr16',
    
    # Candoia aspera
    'chr1',
    'chr8',
    'chr10',
    'chr12',
    'chr15',
    'chr17',
    
    # Cerastes gasperettii
    'chr2',
    'chr4',
    'chr7',
    
    # Crotalus adamanteus
    'chr3',
    'chr4',
    'chr6',
    'chr11',
    'chr13',
    'chr14',
    'chr18',
    
    # Elaphe schrenckii
    'chr3',
    'chr5',
    'chr6',
    'chr7',
    'chr11',
    'chr13',
    'chr15',
    'chr16',
    
    # Gloydius ussuriensis
    'chr2',
    'chr3',
    'chr5',
    'chr9',
    'chr10',
    'chr13',
    'chr15',
    'chr16',
    
    # Gloydius shedaoensis
    'chr9',
    'chr15',
    
    # Naja naja
    'chr1',
    'chr4',
    'chr7',
    
    # Vipera berus
    'chr2',
    'chr5',
    'chr6',
    'chr11',
    'chr13',
    'chr15',
    'chr17',
    'chrZ',
    
    # Xenopeltis unicolor
    'chr1',
    'chr3',
    'chr4'
    
  ),
  
  stringsAsFactors = F
)


# ============================================================
# plotting parameters
# ============================================================

min_chr_genes <- 1


# ------------------------------------------------------------
# canvas
#
# Slightly wider to accommodate long scale annotation
# on the LEFT side of scale bar.
# ------------------------------------------------------------

plot_width <- 27
plot_height <- 13.5


# ------------------------------------------------------------
# font sizes
# ------------------------------------------------------------

species_font_size <- 29
chromosome_font_size <- 18 
scale_font_size <- species_font_size


# ------------------------------------------------------------
# plot theme
# ------------------------------------------------------------

rip_theme <- theme(panel.background = element_rect(fill = 'white', color = NA),
                   plot.background = element_rect(fill = 'white', color = NA),
                   panel.grid = element_blank(),
                   panel.border = element_blank(),
                   axis.ticks = element_blank(),
                   axis.text.x = element_blank(),
                   axis.text.y = element_text(size = species_font_size, face = 'italic', color = 'black'),
  
  # remove old x-axis title
  axis.title.x = element_blank(),
  plot.margin = margin(t = 38, r = 35, b = 18, l = 25))


# ============================================================
# temporary graphics device
# ============================================================

tmp_pdf <- tempfile(fileext = '.pdf')
pdf(file = tmp_pdf, width = plot_width, height = plot_height)


# ============================================================
# generate riparian plot
# ============================================================

rip <- plot_riparian(gsParam = gs, 
                     genomeIDs = genomeIDs,
                     refGenome = 'Gloydius_ussuriensis',
                     useOrder = T,
                     forceRecalcBlocks = F,
                     labelTheseGenomes = genomeIDs,
                     customRefChrOrder = ref_chr_order,
                     minChrLen2plot = min_chr_genes,
                     reorderBySynteny = T,
                     syntenyWeight = 0.5,
                     gapProp = 0.004,
                     scaleGapSize = 0.20,
                     scaleBraidGap = 0.15,
                     braidAlpha = 0.55,
                     chrFill = 'grey90',
                     chrBorderCol = 'black',
                     chrBorderLwd = 0.40,
                     chrLabFontSize = chromosome_font_size,
                     chrExpand = 1.25,
                     chrLabFun = chr_lab_fun,
                     invertTheseChrs = invertTheseChrs,
                     
                     # remove GENESPACE's bottom description
                     xlabel = NULL,
                     addThemes = rip_theme,
                     verbose = T)


dev.off()
unlink(tmp_pdf)


# ============================================================
# extract ggplot object
# ============================================================

p <- rip$plotData$ggplotObj


# ============================================================
# remove asterisks from manually inverted chromosomes
# ============================================================

for (i in seq_along(p$layers)) {
  
  layer_data <- p$layers[[i]]$data
  
  
  if (!is.null(layer_data) &&
      is.data.frame(layer_data) &&
      nrow(layer_data) > 0) {
    
    char_cols <- names(layer_data)[
      vapply(layer_data, is.character, logical(1))
    ]
    
    
    for (j in char_cols) {
      
      layer_data[[j]] <- sub('\\*$', '', layer_data[[j]])

    }
    
    p$layers[[i]]$data <- layer_data
    
  }
  
}


# ------------------------------------------------------------
# remove asterisks from source chromosome data
# ------------------------------------------------------------

if ('chrLab' %in% colnames(rip$plotData$sourceData$chromosomes)) {
  rip$plotData$sourceData$chromosomes$chrLab <- sub('\\*$', '', rip$plotData$sourceData$chromosomes$chrLab)
}


# ============================================================
# chromosome plotting data
# ============================================================

chr_plot_data <- as.data.table(rip$plotData$sourceData$chromosomes)


# ------------------------------------------------------------
# verify W absent
# ------------------------------------------------------------

if (any(is_w_chr(chr_plot_data$chr), na.rm = T)) {
  stop('Explicit W chromosome still present in final plot.')
}


# ============================================================
# locate GENESPACE scale bar
# ============================================================

scale_layer_index <- NA_integer_
scale_bar_data <- NULL


for (i in seq_along(p$layers)) {
  layer_data <- p$layers[[i]]$data
  
  if (is.null(layer_data) ||
    !is.data.frame(layer_data) ||
    nrow(layer_data) == 0) {
    
    next
    
  }
  
  
  required_scale_cols <- c('line', 'x', 'xend', 'y', 'yend')
  
  if (all(required_scale_cols %in% names(layer_data)) &&
      all(c('left', 'right', 'mid') %in% layer_data$line)) {
    
    scale_layer_index <- i
    scale_bar_data <- as.data.table(layer_data)
  
    break
    
  }
}


if (is.na(scale_layer_index)) {
  stop('Could not locate GENESPACE scale-bar layer.')
}


# ============================================================
# scale-bar geometry
# ============================================================

scale_mid <- scale_bar_data[line == 'mid']
scale_left <- min(scale_mid$x, scale_mid$xend)
scale_right <- max(scale_mid$x, scale_mid$xend)
scale_mid_x <- (scale_left + scale_right) / 2
scale_mid_y <- scale_mid$y[1]

scale_top <- max(c(scale_bar_data$y, scale_bar_data$yend), na.rm = T)
scale_bottom <- min(c(scale_bar_data$y, scale_bar_data$yend), na.rm = T)

scale_bar_height <- (scale_top - scale_bottom)


# ------------------------------------------------------------
# overall x span
# ------------------------------------------------------------

plot_x_min <- min(chr_plot_data$x1, na.rm = T)
plot_x_max <- max(chr_plot_data$x2, na.rm = T)
plot_x_span <- (plot_x_max - plot_x_min)


# ============================================================
# hide original GENESPACE scale-bar text
# ============================================================

for (i in seq_along(p$layers)) {
  
  layer_data <- p$layers[[i]]$data
  
  if (is.null(layer_data) ||
      !is.data.frame(layer_data) ||
      nrow(layer_data) == 0) {
    
    next
    
  }
  
  if ('line' %in% names(layer_data) &&
      nrow(layer_data) == 1 &&
      all(layer_data$line == 'mid') &&
      inherits(p$layers[[i]]$geom, 'GeomText')) {
    
    p$layers[[i]]$aes_params$alpha <- 0
    
  }
}


# ============================================================
# custom scale annotations
# ============================================================


# ------------------------------------------------------------
# make the scale text appear above scale bar
# ------------------------------------------------------------

scale_value_y <- (scale_top + 0.65 * scale_bar_height)


# ------------------------------------------------------------
# place scale description immediately LEFT of scale bar
#
# hjust = 1 means the RIGHT EDGE of the text terminates
# at scale_description_x.
# ------------------------------------------------------------

scale_description_x <- (scale_left - 0.025 * plot_x_span)
scale_description_y <- scale_mid_y


# ============================================================
# add custom scale annotations
# ============================================================

p <- p +
  
# ----------------------------------------------------------
# value above scale bar
# ----------------------------------------------------------

annotate(geom = 'text',
         x = scale_mid_x,
         y = scale_value_y,
         label = '5000 genes',
         size = scale_font_size / ggplot2::.pt,
         hjust = 0.5,
         vjust = 0.5,
         color = 'black') +
  
  
# ----------------------------------------------------------
# description LEFT of scale bar
# ----------------------------------------------------------

annotate(geom = 'text',
         x = scale_description_x,
         y = scale_mid_y,
         label = 'Chromosomes scaled by the number of genes',
         size = scale_font_size / ggplot2::.pt,
         hjust = 1,
         vjust = 0.5,
         color = 'black')


# ============================================================
# species labels
# ============================================================

species_plot_data <- chr_plot_data[!duplicated(genome)]
setorder(species_plot_data, y1)

species_breaks <- (species_plot_data$y1 + species_plot_data$y2) / 2
species_labels <- gsub('_', ' ', species_plot_data$genome)


# ------------------------------------------------------------
# replace y-axis species labels
# ------------------------------------------------------------

p <- p +
  scale_y_continuous(breaks = species_breaks,
                     labels = species_labels,
                     expand = c(0.01, 0.01),
                     name = NULL) +
  labs(x = NULL) +
  theme(axis.text.y = element_text(size = species_font_size, face = 'italic', color = 'black'),
        axis.title.x = element_blank())


# ============================================================
# output files
# ============================================================

pdf_out <- file.path(out_dir, 'Gloydius_ussuriensis_macrosynteny_geneScaled_scaleLeft_v9.pdf')
png_out <- file.path(out_dir, 'Gloydius_ussuriensis_macrosynteny_geneScaled_scaleLeft_v9.png')

rds_out <- file.path(out_dir, 'Gloydius_ussuriensis_macrosynteny_geneScaled_scaleLeft_v9.rds')
chr_out <- file.path(out_dir, 'Gloydius_ussuriensis_macrosynteny_geneScaled_scaleLeft_v9_chromosomes.tsv')


# ============================================================
# save outputs
# ============================================================

# PDF
ggsave(filename = pdf_out,
       plot = p,
       width = plot_width,
       height = plot_height,
       units = 'in',
       device = 'pdf')


# PNG
ggsave(filename = png_out,
       plot = p,
       width = plot_width,
       height = plot_height,
       units = 'in',
       dpi = 300)


# RDS
saveRDS(rip, rds_out)


# plot data
fwrite(chr_plot_data, chr_out, sep = '\t')
```