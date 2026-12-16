# Tissue-development-specific-response-to-cold-stress
Drosophila melanogaster females were exposed to a time series of chilling temperatures that ultimately induced chill coma. We sampled adult gut, ovary and central nervous system tissues, as well as larval gut at 21oC, 7oC 0oC and then a recovery temperature of 21oC (21A). We then performed standard mRNAseq followed by DE analyses.

Adult and larval experiments were performed separately. Raw reads can be found under NCBI SRA accession: PRJNA1456191. 

The steps for trimming, read mapping and counting can be found in the Upstream directory: [scripts/upstream](https://github.com/mch246/Tissue-development-specific-response-to-cold-stress/tree/6fbc73d93b6aad1572c1ec13112a518a0c73d090/scripts/upstream). 

Scripts for adult and larval STAR analyses are separate. Adult analyses: [scripts/upstream/Adult](https://github.com/mch246/Tissue-development-specific-response-to-cold-stress/tree/6fbc73d93b6aad1572c1ec13112a518a0c73d090/scripts/upstream/Adult); larval analyses: [scripts/upstream/LarvalGut](https://github.com/mch246/Tissue-development-specific-response-to-cold-stress/tree/6fbc73d93b6aad1572c1ec13112a518a0c73d090/scripts/upstream/LarvalGut).

Script for adult and larval Salmon analysis is combined:[scripts/upstream/Salmon](https://github.com/mch246/Tissue-development-specific-response-to-cold-stress/tree/6fbc73d93b6aad1572c1ec13112a518a0c73d090/scripts/upstream/Salmon)

The resulting count matricies can be found here for adults: [AdultCounts](https://github.com/mch246/Tissue-development-specific-response-to-cold-stress/tree/6fbc73d93b6aad1572c1ec13112a518a0c73d090/AdultCounts) and here for larvae: [LarvalCounts](https://github.com/mch246/Tissue-development-specific-response-to-cold-stress/tree/6fbc73d93b6aad1572c1ec13112a518a0c73d090/LarvalCounts). These were used as input for differential expression (DE) analysis [scripts/downstream/DEAnalysis.R](https://github.com/mch246/Tissue-development-specific-response-to-cold-stress/blob/6fbc73d93b6aad1572c1ec13112a518a0c73d090/scripts/downstream/DEAnalysis.R). The sampleInfo used for adults can be found here: [DataFrameInput.csv](https://github.com/mch246/Tissue-development-specific-response-to-cold-stress/blob/6fbc73d93b6aad1572c1ec13112a518a0c73d090/DataFrameInput.csv) and for larvae here: [MappingSeqIdsToSampleIds.txt](https://github.com/mch246/Tissue-development-specific-response-to-cold-stress/blob/6fbc73d93b6aad1572c1ec13112a518a0c73d090/MappingSeqIdsToSampleIds.txt).


