container: "docker://condaforge/miniforge3:latest"

rule all:
    input:  
        "ibis_hts_FINALIZED.tsv.gz"


rule generate_features_train:
    output:
        "data/generated_train/pbm_LEUTX_train_.txt"
    log:
        "logs/generate_features_train.log"
    conda:
        "envs/r_env.yaml"
    shell:
        "Rscript scripts/generate_train.R > {log} 2>&1"


rule generate_features_train_leaderboard:
    output:
        "data/generated_train/sms_ZNF362_train_.txt"
    log:
        "logs/generate_features_train.log"
    conda:
        "envs/r_env.yaml"
    shell:
        "Rscript scripts/generate_train_leaderboard.R > {log} 2>&1"


rule generate_features_test:
    output:
        "data/generated_test/PBM_test.txt"
    log:
        "logs/generate_features_test.log"
    conda:
        "envs/r_env.yaml"
    shell:
        "Rscript scripts/generate_test.R > {log} 2>&1"


rule train_predict:
    input:
        "data/generated_test/PBM_test.txt",
        "data/generated_train/pbm_LEUTX_train_.txt"
        "data/generated_train/sms_ZNF362_train_.txt"
    output:
        "ibis_hts_FINALIZED.tsv.gz"
    log:
        "logs/train_predict.log"
    conda:
        "envs/python_env.yaml"
    shell:
        "python scripts/train_predict.py > {log} 2>&1"
