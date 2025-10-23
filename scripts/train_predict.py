import pandas as pd
from catboost import CatBoostClassifier, Pool
from sklearn.model_selection import train_test_split
import numpy as np
from scipy.io import mmread
from Bio import SeqIO

def gather_participants(file):
    tags = []
    for record in SeqIO.parse(file, "fasta"):
        tag = record.id
        tags.append(tag)
    return tags


alien_tfs = {
    "CAMTA1": ["PRDM5", "SP140", "ZNF407", "GABPA", "USF3", "ZBED2", "MYF6", "SALL3", "ZNF367", "ZNF648", "ZNF518B", "ZBED5", "ZNF251", "ZNF493", "ZNF20", "PRDM13", "ZNF395"],
    "LEUTX": ["PRDM5", "SP140", "ZNF407", "GABPA", "USF3", "ZBED2", "MYF6", "SALL3", "CAMTA1", "ZNF367", "ZNF648", "ZNF518B", "ZBED5", "ZNF251", "ZNF493", "ZNF20", "PRDM13", "ZNF395"],
    "BED ZF": ["PRDM5", "SP140", "ZNF407", "GABPA", "USF3", "MYF6", "SALL3", "CAMTA1", "ZNF367", "ZNF648", "ZNF518B", "ZNF251", "ZNF493", "ZNF20", "PRDM13", "ZNF395"],
    "bHLH": ["PRDM5", "SP140", "ZNF407", "GABPA", "ZBED2", "SALL3", "CAMTA1", "ZNF367", "ZNF648", "ZNF518B", "ZBED5", "ZNF251", "ZNF493", "ZNF20", "PRDM13", "ZNF395"],
    "C2H2 ZF": ["SP140", "CAMTA1", "GABPA", "USF3", "ZBED2", "MYF6", "ZNF367", "ZNF648", "ZNF518B", "ZBED5", "ZNF251", "ZNF493", "ZNF20", "PRDM13", "ZNF395"],
}

grouped_tfs = {
    "BED ZF": ["ZBED5", "ZBED2"],
    "bHLH": ["MYF6", "USF3"],
    "C2H2 ZF": ["PRDM13", "ZNF395", "ZNF20", "ZNF493", "ZNF251", "ZNF518B", "ZNF648", "ZNF367", "SALL3", "PRDM5", "ZNF407"],
}

test_pbm = mmread(f"data/generated_test/PBM_test.txt").tocsc().astype(np.float32)
test_pbm = pd.DataFrame.sparse.from_spmatrix(test_pbm)
test_pbm_col_names = np.genfromtxt(f"data/generated_test/PBM_test_colnames.txt", dtype=str)
test_pbm_var_names = np.genfromtxt(f"data/generated_test/PBM_test_rownames.txt", dtype=str)
master_pbm = pd.DataFrame(gather_participants(f"data/IBIS.test_data.Leaderboard.v3/PBM_participants.fasta"), columns=["tag"])


for tf in ["ZBED2", "LEUTX", "ZBED5", "MYF6", "USF3"]:
    train = mmread(f"data/generated_train/pbm_{tf}_train_.txt").tocsr()
    y = np.ravel(np.array(train[:, -1].todense()))
    X = train[:, :-1]
    df = pd.DataFrame.sparse.from_spmatrix(X)
        
    np.random.seed(42)
    X_train, X_test, y_train, y_test = train_test_split(df, y, test_size=0.1, shuffle=True, random_state=42)
    train_pool = Pool(X_train, y_train)
    test_pool = Pool(X_test, y_test)
    np.random.seed(42)
    clf = CatBoostClassifier(
        iterations=500,
        thread_count=16,
        random_seed=42
        
    )
    clf.fit(train_pool, eval_set=test_pool, metric_period=10, plot=False, verbose=1)
    pred = clf.predict_proba(test_pbm)[:, 1]
    predictions = dict(zip(test_pbm_var_names, pred))
    master_pbm[tf.upper()] = master_pbm["tag"].map(predictions)
        
master_pbm.round(5).to_csv("ibis_pbm_FINALIZED.tsv.gz", sep="\t", index=None, compression="gzip")


test_sms = mmread(f"data/generated_test/SMS_test.txt").tocsc().astype(np.float32)
test_sms = pd.DataFrame.sparse.from_spmatrix(test_sms)
test_sms_col_names = np.genfromtxt(f"data/generated_test/SMS_test_colnames.txt", dtype=str)
test_sms_var_names = np.genfromtxt(f"data/generated_test/SMS_test_rownames.txt", dtype=str)
master_sms = pd.DataFrame(gather_participants(f"data/IBIS.test_data.Leaderboard.v3/SMS_participants.fasta"), columns=["tag"])


for tf in ["CAMTA1"]:
    aliens = alien_tfs[tf]

    X_tmp = mmread(f"data/generated_train/sms_{aliens[0]}_train_.txt").tocsr()
    y_tmp = np.ravel(np.array(X_tmp[:, -1].todense()))
    X_tmp = X_tmp[:, :-1]
    X_tmp = X_tmp[y_tmp[(y_tmp == 1)], :]
    df_aliens = pd.DataFrame.sparse.from_spmatrix(X_tmp)

    for alien in aliens[1:]:
        X_tmp = mmread(f"data/generated_train/sms_{alien}_train_.txt").tocsr()
        y_tmp = np.ravel(np.array(X_tmp[:, -1].todense()))
        X_tmp = X_tmp[:, :-1]
        X_tmp = X_tmp[y_tmp[(y_tmp == 1)], :]
        df_aliens = pd.concat([df_aliens, pd.DataFrame.sparse.from_spmatrix(X_tmp)], axis=0)

    train = mmread(f"data/generated_train/sms_{tf}_train_.txt").tocsr()
    y = np.ravel(np.array(train[:, -1].todense()))
    X = train[:, :-1]
    df = pd.DataFrame.sparse.from_spmatrix(X)
    aliens_sampled = df_aliens.sample(
    np.min(
                [
                    np.sum(np.logical_not(y)),
                    df_aliens.shape[0]
                    
                        ]
            )
    )
    df = pd.concat([df, aliens_sampled], axis=0)
    y = np.concatenate([y, [0 for i in range(aliens_sampled.shape[0])]])
        
    np.random.seed(42)
    X_train, X_test, y_train, y_test = train_test_split(df, y, test_size=0.1, shuffle=True, random_state=42)
    train_pool = Pool(X_train, y_train)
    test_pool = Pool(X_test, y_test)
    np.random.seed(42)
    clf = CatBoostClassifier(
            iterations=500,
            thread_count=16,
            random_seed=42
            
    )
    clf.fit(train_pool, eval_set=test_pool, metric_period=10, plot=False, verbose=1)
    pred = clf.predict_proba(test_sms)[:, 1]
    predictions = dict(zip(test_sms_var_names, pred))
    master_sms[tf.upper()] = master_sms["tag"].map(predictions)
        

for tf_family in ["bHLH", "BED ZF", "C2H2 ZF"]:
    aliens = alien_tfs[tf_family]
    
    X_tmp = mmread(f"data/generated_train/sms_{aliens[0]}_train_.txt").tocsr()
    y_tmp = np.ravel(np.array(X_tmp[:, -1].todense()))
    X_tmp = X_tmp[:, :-1]
    X_tmp = X_tmp[y_tmp[y_tmp == 1], :]
    df_aliens = pd.DataFrame.sparse.from_spmatrix(X_tmp)
    
    for alien in aliens[1:]:
        X_tmp = mmread(f"data/generated_train/sms_{alien}_train_.txt").tocsr()
        y_tmp = np.ravel(np.array(X_tmp[:, -1].todense()))
        X_tmp = X_tmp[:, :-1]
        X_tmp = X_tmp[y_tmp[y_tmp == 1], :]
        df_aliens = pd.concat([df_aliens, pd.DataFrame.sparse.from_spmatrix(X_tmp)], axis=0)
        df_aliens["tf"] = alien
    
    tfs = grouped_tfs[tf_family]
    X_tmp = mmread(f"data/generated_train/sms_{tfs[0]}_train_.txt").tocsr()
    y_tmp = np.ravel(np.array(X_tmp[:, -1].todense()))
    X_tmp = X_tmp[:, :-1]
    df_grouped = pd.DataFrame.sparse.from_spmatrix(X_tmp)
    df_grouped["tf"] = tfs[0]
    
    for tf in tfs[1:]:
        X_tmp = mmread(f"data/generated_train/sms_{tf}_train_.txt").tocsr() 
        y_tmp = np.concatenate([y_tmp, np.ravel(np.array(X_tmp[:, -1].todense()))])
        X_tmp = X_tmp[:, :-1]
        temp_grouped = pd.DataFrame.sparse.from_spmatrix(X_tmp)
        temp_grouped["tf"] = tf
        df_grouped = pd.concat([df_grouped, temp_grouped], axis=0)
    
    df = df_grouped
    y = y_tmp
  
    aliens_sampled = df_aliens.sample(
        np.min(
            [
                np.sum(np.logical_not(y)),
                df_aliens.shape[0]
                
                    ]
        )
    )
    df = pd.concat([df, aliens_sampled], axis=0)
    y = np.concatenate([y, [0 for i in range(aliens_sampled.shape[0])]])
    np.random.seed(42)
    X_train, X_test, y_train, y_test = train_test_split(df, y, test_size=0.1, shuffle=True, random_state=42)
    train_pool = Pool(X_train, y_train, cat_features=["tf"])
    test_pool = Pool(X_test, y_test, cat_features=["tf"])
    np.random.seed(42)
    clf = CatBoostClassifier(
        iterations=500,
        thread_count=16,
        random_seed=42
        
    )
    clf.fit(train_pool, eval_set=test_pool, metric_period=10, plot=False, verbose=1)

    
    if tf_family == "bHLH":
        for inference_tf in ["USF3"]:
            test_sms["tf"] = inference_tf
            pred = clf.predict_proba(test_sms)[:, 1]
            predictions = dict(zip(test_sms_var_names, pred))
            master_sms[inference_tf.upper()] = master_sms["tag"].map(predictions)
    elif tf_family == "BED ZF":
        for inference_tf in ["ZBED2", "ZBED5"]:
            test_sms["tf"] = inference_tf
            pred = clf.predict_proba(test_sms)[:, 1]
            predictions = dict(zip(test_sms_var_names, pred))
            master_sms[inference_tf.upper()] = master_sms["tag"].map(predictions)
    elif tf_family == "C2H2 ZF":
        for inference_tf in ["ZNF367", "ZNF648", "ZNF251", "ZNF493", "PRDM13", "ZNF395"]:
            test_sms["tf"] = inference_tf
            pred = clf.predict_proba(test_sms)[:, 1]
            predictions = dict(zip(test_sms_var_names, pred))
            master_sms[inference_tf.upper()] = master_sms["tag"].map(predictions)

master_sms.round(5).to_csv("ibis_sms_FINAL_SUBMISSION.tsv.gz", sep="\t", index=None, compression="gzip")


test_hts = mmread(f"data/generated_test/HTS_test.txt").tocsc().astype(np.float32)
test_hts = pd.DataFrame.sparse.from_spmatrix(test_hts)
test_hts_col_names = np.genfromtxt(f"data/generated_test/HTS_test_colnames.txt", dtype=str)
test_hts_var_names = np.genfromtxt(f"data/generated_test/HTS_test_rownames.txt", dtype=str)
master_hts = pd.DataFrame(gather_participants(f"data/IBIS.test_data.Leaderboard.v3/HTS_participants.fasta"), columns=["tag"])


for tf in ["CAMTA1","LEUTX"]:
    aliens = alien_tfs[tf]

    X_tmp = mmread(f"data/generated_train/hts_{aliens[0]}_train_.txt").tocsr()
    y_tmp = np.ravel(np.array(X_tmp[:, -1].todense()))
    X_tmp = X_tmp[:, :-1]
    X_tmp = X_tmp[y_tmp[(y_tmp == 1)], :]
    df_aliens = pd.DataFrame.sparse.from_spmatrix(X_tmp)

    for alien in aliens[1:]:
        X_tmp = mmread(f"data/generated_train/hts_{alien}_train_.txt").tocsr()
        y_tmp = np.ravel(np.array(X_tmp[:, -1].todense()))
        X_tmp = X_tmp[:, :-1]
        X_tmp = X_tmp[y_tmp[(y_tmp == 1)], :]
        df_aliens = pd.concat([df_aliens, pd.DataFrame.sparse.from_spmatrix(X_tmp)], axis=0)

    train = mmread(f"data/generated_train/hts_{tf}_train_.txt").tocsr()
    y = np.ravel(np.array(train[:, -1].todense()))
    X = train[:, :-1]
    df = pd.DataFrame.sparse.from_spmatrix(X)
    aliens_sampled = df_aliens.sample(
    np.min(
                [
                    np.sum(np.logical_not(y)),
                    df_aliens.shape[0]
                    
                        ]
            )
    )
    df = pd.concat([df, aliens_sampled], axis=0)
    y = np.concatenate([y, [0 for i in range(aliens_sampled.shape[0])]])
        
    np.random.seed(42)
    X_train, X_test, y_train, y_test = train_test_split(df, y, test_size=0.1, shuffle=True, random_state=42)
    train_pool = Pool(X_train, y_train)
    test_pool = Pool(X_test, y_test)
    np.random.seed(42)
    clf = CatBoostClassifier(
            iterations=500,
            thread_count=16,
            random_seed=42
            
    )
    clf.fit(train_pool, eval_set=test_pool, metric_period=10, plot=False, verbose=1)
    pred = clf.predict_proba(test_hts)[:, 1]
    predictions = dict(zip(test_hts_var_names, pred))
    master_hts[tf.upper()] = master_hts["tag"].map(predictions)

    
        
for tf_family in ["bHLH", "BED ZF", "C2H2 ZF"]:
    aliens = alien_tfs[tf_family]
    
    X_tmp = mmread(f"data/generated_train/hts_{aliens[0]}_train_.txt").tocsr()
    y_tmp = np.ravel(np.array(X_tmp[:, -1].todense()))
    X_tmp = X_tmp[:, :-1]
    X_tmp = X_tmp[y_tmp[y_tmp == 1], :]
    df_aliens = pd.DataFrame.sparse.from_spmatrix(X_tmp)
    
    for alien in aliens[1:]:
        X_tmp = mmread(f"data/generated_train/hts_{alien}_train_.txt").tocsr()
        y_tmp = np.ravel(np.array(X_tmp[:, -1].todense()))
        X_tmp = X_tmp[:, :-1]
        X_tmp = X_tmp[y_tmp[y_tmp == 1], :]
        df_aliens = pd.concat([df_aliens, pd.DataFrame.sparse.from_spmatrix(X_tmp)], axis=0)
        df_aliens["tf"] = alien
    
    tfs = grouped_tfs[tf_family]
    X_tmp = mmread(f"data/generated_train/hts_{tfs[0]}_train_.txt").tocsr()
    y_tmp = np.ravel(np.array(X_tmp[:, -1].todense()))
    X_tmp = X_tmp[:, :-1]
    df_grouped = pd.DataFrame.sparse.from_spmatrix(X_tmp)
    df_grouped["tf"] = tfs[0]
    
    for tf in tfs[1:]:
        X_tmp = mmread(f"data/generated_train/hts_{tf}_train_.txt").tocsr()
        y_tmp = np.concatenate([y_tmp, np.ravel(np.array(X_tmp[:, -1].todense()))])
        X_tmp = X_tmp[:, :-1]
        temp_grouped = pd.DataFrame.sparse.from_spmatrix(X_tmp)
        temp_grouped["tf"] = tf
        df_grouped = pd.concat([df_grouped, temp_grouped], axis=0)
    
    df = df_grouped
    y = y_tmp

  
    aliens_sampled = df_aliens.sample(
        np.min(
            [
                np.sum(np.logical_not(y)),
                df_aliens.shape[0]
                
                    ]
        )
    )
    df = pd.concat([df, aliens_sampled], axis=0)
    y = np.concatenate([y, [0 for i in range(aliens_sampled.shape[0])]])
    np.random.seed(42)
    X_train, X_test, y_train, y_test = train_test_split(df, y, test_size=0.1, shuffle=True, random_state=42)
    train_pool = Pool(X_train, y_train, cat_features=["tf"])
    test_pool = Pool(X_test, y_test, cat_features=["tf"])
    np.random.seed(42)
    clf = CatBoostClassifier(
        iterations=500,
        thread_count=16,
        random_seed=42
        
    )
    clf.fit(train_pool, eval_set=test_pool, metric_period=10, plot=False, verbose=1)

    if tf_family == "bHLH":
        for inference_tf in grouped_tfs[tf_family]:
            test_hts["tf"] = inference_tf
            pred = clf.predict_proba(test_hts)[:, 1]
            predictions = dict(zip(test_hts_var_names, pred))
            master_hts[inference_tf.upper()] = master_hts["tag"].map(predictions)
    elif tf_family == "BED ZF":
        for inference_tf in grouped_tfs[tf_family]:
            test_hts["tf"] = inference_tf
            pred = clf.predict_proba(test_hts)[:, 1]
            predictions = dict(zip(test_hts_var_names, pred))
            master_hts[inference_tf.upper()] = master_hts["tag"].map(predictions)
    elif tf_family == "C2H2 ZF":
        for inference_tf in grouped_tfs[tf_family]:
            test_hts["tf"] = inference_tf
            pred = clf.predict_proba(test_hts)[:, 1]
            predictions = dict(zip(test_hts_var_names, pred))
            master_hts[inference_tf.upper()] = master_hts["tag"].map(predictions)

master_hts.round(5).to_csv(
    "ibis_hts_FINALIZED.tsv.gz", sep="\t", index=None, compression="gzip"
)

