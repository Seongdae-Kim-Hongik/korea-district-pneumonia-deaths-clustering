#!/usr/bin/env python3
# make_pool_sets_pneu.py - Writes the pre-specified model-settings files (main and six sensitivity versions) and the hypothesis table before model fitting.
# Part of the code for: Analysis code for a district-level Bayesian spatiotemporal study of pneumonia deaths in Korea, 2011-2024. License: MIT.
import os, json, hashlib
import pandas as pd
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.dirname(os.path.dirname(HERE)); PAN = os.path.join(ROOT, "02_패널")
POOL = "EXT_canonical_pool_PNEU.csv"
P = pd.read_csv(os.path.join(PAN, POOL), encoding="utf-8-sig"); assert len(P) == 229 * 14 and P.notna().all().all()
FORCED = ["urban_population_share", "physicians_per_1000", "sex_ratio", "fiscal_independence", "pop80_share"]
NEG = ["hit_and_run_rate", "traffic_culture_index", "fires_per_10000"]
POOL_ONLY = ["walking_rate", "moderate_pa_rate", "public_sport_fac_per100k", "village_sport_fac_per100k", "obesity_rate", "smoking_rate", "high_risk_drinking", "basic_livelihood_rate", "screening_uptake"]
POOL_ONLY2 = ["tertiary_educated_share"]
HYP2 = ["influenza_vaccination_rate", "smoking_rate", "chewing_discomfort_65plus", "ltc_hospitals_per100k_65", "older_single_household_share", "basic_livelihood_rate", "general_hospitals_per_100k", "annual_mean_temperature", "walking_rate"]
SENS2 = ["ill_defined_death_share", "moderate_pa_rate", "high_risk_drinking", "obesity_rate", "medical_aid1_per100k", "im_specialists_per100k", "screening_uptake", "tertiary_educated_share"]
X = lambda L: ["ext__" + v for v in L]; XK = lambda v: "ext__" + v
LAB = {
 "urban_population_share": ("Urban population share (%)", "Urban population share (%)"), "physicians_per_1000": ("Physicians per 1,000", "Physicians per 1,000"), "sex_ratio": ("Sex ratio (men per 100 women)", "Sex ratio (men per 100 women)"),
 "fiscal_independence": ("Fiscal independence (%)", "Fiscal independence (%)"), "pop80_share": ("Population aged 80+ (%)", "Population aged 80+ (%)"),
 "hit_and_run_rate": ("Hit-and-run rate", "Hit-and-run rate"), "traffic_culture_index": ("Traffic culture index", "Traffic culture index"), "fires_per_10000": ("Fires per 10,000", "Fires per 10,000"),
 "walking_rate": ("Walking practice rate (%)", "Walking practice rate (%)"), "moderate_pa_rate": ("Moderate physical activity rate (%)", "Moderate physical activity rate (%)"),
 "public_sport_fac_per100k": ("Public sports facilities per 100,000", "Public sports facilities per 100,000"), "village_sport_fac_per100k": ("Village sports facilities per 100,000", "Village sports facilities per 100,000"),
 "obesity_rate": ("Self-reported obesity (%)", "Self-reported obesity (%)"), "smoking_rate": ("Current smoking (%)", "Current smoking (%)"), "high_risk_drinking": ("High-risk drinking (%)", "High-risk drinking (%)"),
 "basic_livelihood_rate": ("Basic livelihood security recipients (%)", "Basic livelihood security recipients (%)"), "screening_uptake": ("General health screening uptake (%)", "General health screening uptake (%)"),
 "tertiary_educated_share": ("Tertiary-educated share (%)", "Tertiary-educated share (%)"), "influenza_vaccination_rate": ("Influenza vaccination rate, adults (%)", "Influenza vaccination rate, adults (%)"), "chewing_discomfort_65plus": ("Chewing discomfort, aged 65+ (%)", "Chewing discomfort, aged 65+ (%)"),
 "ltc_hospitals_per100k_65": ("Long-term care hospitals per 100,000 aged 65+", "Long-term care hospitals per 100,000 aged 65+"), "older_single_household_share": ("Older adults living alone, households (%)", "Older adults living alone, households (%)"),
 "general_hospitals_per_100k": ("General hospitals per 100,000", "General hospitals per 100,000"), "annual_mean_temperature": ("Annual mean temperature (°C)", "Annual mean temperature (°C)"),
 "ill_defined_death_share": ("Ill-defined causes among deaths (%)", "Ill-defined causes among deaths (%)"), "medical_aid1_per100k": ("Medical Aid type 1 patients per 100,000", "Medical Aid type 1 patients per 100,000"),
 "im_specialists_per100k": ("Internal medicine specialists per 100,000", "Internal medicine specialists per 100,000")}
EXP2 = {"influenza_vaccination_rate": "- (vaccination lowers influenza and secondary bacterial pneumonia deaths)", "smoking_rate": "+ (impaired mucociliary clearance and pneumococcal risk)",
        "chewing_discomfort_65plus": "+ (poor oral health and dysphagia raise aspiration pneumonia risk)", "ltc_hospitals_per100k_65": "+ (concentration of frail residents, institutional transmission and in-facility deaths)",
        "older_single_household_share": "+ (isolation delays care seeking)", "basic_livelihood_rate": "+ (deprivation, comorbidity and crowding)",
        "general_hospitals_per_100k": "- (acute care access)", "annual_mean_temperature": "- (colder districts have longer respiratory virus seasons)", "walking_rate": "- (physical activity, one factor among several)"}
WIN = {"W1_2011-15": [2011, 2015], "W2_2016-19": [2016, 2019], "W3_2020-24": [2020, 2024]}
pov = [{"year": 2023, "fbd_region": "경상남도창원시", "population": 1009038, "source": "KOSIS 2023 resident registration total, integrated Changwon city (corrected 2023 population)"}]
OUTLAB = "Deaths from pneumonia (ICD-10 J12-J18), Statistics Korea cause-of-death statistics by district, both sexes, annual, 2011-2024"
ELAB = "age-standardised expected pneumonia deaths (indirect standardisation to national annual rates; reference dataset E)"
def make(ver):
    HYP = HYP2; SENS = SENS2; EXP = EXP2
    SETS = {"S1_narrative_full": X(HYP2), "S2_core": X(["influenza_vaccination_rate", "smoking_rate", "chewing_discomfort_65plus", "ltc_hospitals_per100k_65", "older_single_household_share", "basic_livelihood_rate"]),
             "S3_host_defence": X(["influenza_vaccination_rate", "smoking_rate", "chewing_discomfort_65plus"]), "S4_care_setting": X(["ltc_hospitals_per100k_65", "general_hospitals_per_100k"]),
             "S5_social_vulnerability": X(["older_single_household_share", "basic_livelihood_rate"]), "S6_environment_activity": X(["annual_mean_temperature", "walking_rate"])}
    allv = ["pneu_deaths", "pneu_pop"] + FORCED + NEG + sorted(set(POOL_ONLY + HYP2 + POOL_ONLY2 + SENS2))
    return {"tag": "PNEU", "outcome_column": "ext__pneu_deaths", "outcome_label_en": OUTLAB, "disease_en": "Pneumonia mortality", "disease_ko": "PNEU",
            "pathway": "host defense / aspiration / care setting / social vulnerability / acute-care access / cold / activity (walking as one factor among several)",
            "offset": "ext__pneu_pop", "exclude_years": [], "forced": X(FORCED), "negative_controls": X(NEG),
            "offset_E_column": "E_std", "offset_E_file": "PNEU_Estd.csv", "offset_E_label": ELAB, "graph": "593-edge contact graph (ST_GRAPH)",
            "population_override": pov, "sensitivity_only_extra": X(SENS), "version": ver,
            "fixed_on": "fixed before model fitting",
            "sets": SETS, "transform": {XK(v): "none" for v in FORCED + NEG + POOL_ONLY + HYP2 + POOL_ONLY2 + SENS2},
            "expected_direction": {XK(k): v for k, v in EXP.items()},
            "rules": {"vif_action": "drop", "likelihood": "lower WAIC of Poisson / negative binomial with fixed controls only", "set_choice": "lowest WAIC; within 4, fewer variables", "credible": "95% CrI excludes 1", "vif_drop": 10, "multiverse_specs": 200,
                      "main_model_note": "Principal model = S1_narrative_full (eight district factors after the VIF rule + five fixed controls); sets are not changed after fitting.",
                      "years": [2011, 2024], "windows": WIN, "covid_post_from": 2020, "windows_note": "three pre-specified periods", "main_set": "S1_narrative_full"},
            "note": "PNEU = pneumonia deaths (J12-J18), Statistics Korea cause-of-death statistics, resident population denominator.",
            "extra_columns": {"ext__" + v: [POOL, v] for v in allv}}
VERS = {"main": None,
        "s577": ("graph: queen contiguity (577 edges)", {}), "s2": ("no aged-80+ fixed control", {"forced": X(FORCED[:4])}),
        "sc": ("crude expected deaths (population x national annual rate)", {"offset_E_column": "E_crude", "offset_E_label": "crude E (population x national annual rate)"}),
        "x2021": ("2020-2021 excluded", {"exclude_years": [2020, 2021]}), "y1524": ("2015-2024 only", {"exclude_years": [2011, 2012, 2013, 2014]}),
        "x2011": ("2011 excluded", {"exclude_years": [2011]})}
H = []
for ver, spec in VERS.items():
    j = make("main")
    j["version"] = ver
    if spec:
        j["sens_note"] = spec[0]; j.update(spec[1]); j["version"] = ver
        if "forced" in spec[1]: j["sensitivity_only_extra"] = [v for v in j["sensitivity_only_extra"] if v not in j["forced"]]
    fp = os.path.join(HERE, f"sets_PNEU_{ver}.json"); json.dump(j, open(fp, "w"), ensure_ascii=False, indent=1)
    H.append(f"sets_PNEU_{ver}.json sha256={hashlib.sha256(open(fp, 'rb').read()).hexdigest()}")
rows = []
for v in sorted(set(FORCED + NEG + POOL_ONLY + HYP2 + POOL_ONLY2 + SENS2)):
    role = "forced_control" if v in FORCED else "negative_control" if v in NEG else ("pool" if v in POOL_ONLY and v not in HYP2 else "") + (";hypothesis_main" if v in HYP2 else "") + (";sensitivity" if v in POOL_ONLY2 + SENS2 and v not in POOL_ONLY + HYP2 else "")
    rows.append(dict(variable=XK(v), source_column=XK(v), label_en=LAB[v][0], label_ko=LAB[v][0], role=role.strip(";"), expected_direction=EXP2.get(v, "")))
hp = os.path.join(HERE, "hypothesis_table_PNEU.csv"); pd.DataFrame(rows).to_csv(hp, index=False, encoding="utf-8-sig")
H.append("hypothesis_table_PNEU.csv sha256=" + hashlib.sha256(open(hp, "rb").read()).hexdigest())
open(os.path.join(HERE, "sets_PNEU_sha256.txt"), "w").write("\n".join(H) + "\n")
print("\n".join(H))
