## PSMC parameter sensitivity test
Our PSMC run produced a sharp peak indicative of population increase towards the present, and some bootstrap replicates show sharp decreases in Ne immediately following this peak. A paper by Hilgers et al. (2025) demostrated that apparently false PSMC curves (sharp peak in Ne in the second time interval immediately followed by population crash in the first [i.e., most recent] time interval of estimation) can occur when default parameters are used. We also used this paramter and we should realize that this was optimized for humans. 

The time window specification for this default parameter is: 4x1 + 25x2 + 4x1 + 6x1. What this means is, the first four time intervals are grouped into one big interval (hence 4x1), the next 25 intervals are grouped into sets of 2 intervals (hence 25x2), etc. The problem here (as I understand it) is that when Ne is estimated for this large first interval, and when population decline occurs in this interval, PSMC will overcompensate for this by inferring exaggerated Ne peak in the immediately preceding time interval. Obviously, bootstrapping is insufficient to overcome this potential technical artifact because it only serves to test the runs *within* a set parameterization. The only way to directly test for this is modifying this time interval specification.

Here, we will test whether the use of this parameter produced the apparent peak we saw in our primary run. Following the style of Hilgers et al., we will test two different modifications of this time interval parameter:
  1) Dividing the first time interval into 2: `-p 2 + 2 + 25 × 2 + 4 + 6`
  2) Dividing the first time interval into 4: `-p 1 + 1 + 1 + 1 + 25 × 2 + 4 + 6`

We will run this with 500 iterations and examine the primary fit to see if the Ne peak we initially estimated was indeed an artifact.

### Directory structure
Let's setup a suitable directory structure:
```sh
PROJECT="/home/yshin/mendel-nas1/snake_genome_ass/G_ussuriensis_Chromo"
WORK="${PROJECT}/demography_PSMC_param_test"

mkdir -p "${WORK}"/{00_reference,01_haplotypes,02_dipcall,03_consensus,04_psmc,05_model_comparison}

cd "${WORK}"
```

### Diploid consensus sequence using `hifiasm` output
Another thing we are going to do differently here is how we generate the diploid consensus sequence used for PSMC. Rather than mapping the low-coverage Illumina read back to the haploid reference (which we did initially and how it was done in the original PSMC paper by Li and Durbin), we will use the two haplotypes output by `hifiasm` to generate the necessary diploid information. Specifically, we will use `Dipcall` to identify variants from two haplotype assemblies aligned to a common reference.