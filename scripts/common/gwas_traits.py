from __future__ import annotations

DISEASE_TRAITS: dict[str, dict[str, str]] = {
    "ukb": {
        # brain
        "ADHD": "GCST90275149",
        "ALS": "GCST005647",
        "Alzheimer": "GCST90027158",
        "MultipleSclerosis": "GCST90014449",
        "Parkinson": "GCST009324",
        "Stroke": "GCST90104539",
        # gut and endoderm
        "ColorectalCancer": "GCST90475566",  # 100% European study
        "CrohnsDisease": "GCST004132",
        "FastingGlucose": "GCST90002232",
        "IBD": "GCST004131",
        "IBS": "GCST90016564",
        "RheumatoidArthritis": "GCST90837201",  # 100% European study
        "T1D": "GCST90014023",
        "T2D": "GCST90473174",  # European only
        "UlcerativeColitis": "GCST004133",
        # lung
        "Asthma": "GCST90473712",
        "COPD": "GCST90399694",
        "COVID19_severity": "GCST011075",  # European, critical illness
        "FEV1FVC": "GCST007431",
        "IPF": "GCST009758",
        "LungCancer": "GCST004748",
        # retina
        "AMD": "GCST010723",
        "Glaucoma": "GCST90011766",
        "IntraocularPressure": "GCST90624636",
    },
}

DISEASE_N_SAMPLES: dict[str, int] = {
    "ADHD": 58_286, "ALS": 80_610, "Alzheimer": 487_511,
    "MultipleSclerosis": 325_228, "Parkinson": 27_693,
    "Stroke": 1_308_460, "ColorectalCancer": 446_766,
    "CrohnsDisease": 40_266, "FastingGlucose": 200_622, "IBD": 59_957,
    "IBS": 486_601,
    "RheumatoidArthritis": 457_512, "T1D": 520_580, "T2D": 458_440,
    "UlcerativeColitis": 45_975,
    "Asthma": 458_440, "COPD": 995_917, "COVID19_severity": 1_388_342,
    "FEV1FVC": 321_047, "IPF": 11_259, "LungCancer": 85_716,
    "AMD": 105_248,
    "Glaucoma": 216_257, "IntraocularPressure": 82_147,
}
