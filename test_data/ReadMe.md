# This toy dataset is composed of made-up vcf files with the data from: 

Zhang J, Walsh MF, Wu G, Edmonson MN, Gruber TA, Easton J, et al. Germline Mutations in Predisposition Genes in Pediatric Cancer. N Engl J Med. 2015;373(24):2336-46.

 - toy.vcf is a simple unannotated vcf file
 - toy_VEP.ann.vcf.gz is the same toy.vcf annotated with VEP
 
 - toy_multi.vcf is a simple unannotated multi-sample vcf file
 - toy_multi_VEP.ann.vcf.gz is the same multi-sample toy.vcf annotated with VEP  

# TRY

-- I want to sort and prioritise my VCF file
  - ```python tapes.py sort -i ./test_data/toy_multi_VEP.ann.vcf.gz  -o ./test_report/ --tab --by_gene --by_sample --enrichr --disease      "autosomal dominant" --kegg "Pathways in cancer" --list "MLH1 MSH2 MSH6" --BIG```

 
