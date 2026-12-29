"""Links from Recon3D metabolites to names of other compounds, found by hand.

Recon3D itself lists some ChEBI numbers of other compounds ("Penicillin G" for a globoside, HEPES for an
eicosanoid). Found by comparing the numbers with MetaNetX and the names with RefMet, then read one by one.
Used by build_synonyms_v3.py, which leaves the names out, and by name_evidence.py, which must not take
them as proof of a match.
"""

# ChEBI numbers in Recon3D that are another compound; their names are taken out
WRONG_CHEBI = {
    "pa_hs": {"33848": "polycyclic aromatic hydrocarbons"},
    "pac": {"8082": "phenyl acetate"},
    "4hphac": {"31128": "4-acetoxyphenol"},
    "creat": {"16737": "creatinine"},
    "CE2874": {"30661": "thyronine, without iodine"},
    "maltttr": {"62974": "cellotetraose"},
    "CE4876": {"133424": "13,14-dihydro compound"},
    "h2o": {"29356": "oxide", "29412": "oxonium", "16234": "hydroxide"},
    "oh1": {"15377": "water", "33813": "water", "29412": "oxonium"},
    "nh4": {"29337": "amide ion", "29340": "imide ion"},
    "CE2705": {"43120": "6,7-dihydrobiopterin (quinonoid), the entry is the 7,8 form"},
    # the other isomer
    "inost": {"27372": "chiro-inositol"},
    "3aib": {"49097": "D form", "57731": "D form", "16320": "D form"},
    "4hpro_LT": {"27992": "D form"},
    "xu1p__D": {"28566": "L form"},
    "Lfmkynr": {"60051": "D form", "55476": "D form"},
    "lipoate": {"43796": "S form"},
    "CE7090": {"132801": "S form", "132083": "S form"},
    "CE2211": {"11909": "3beta isomer"},
}
# single names of another compound ("*" = all names of the entry)
WRONG_NAMES = {
    "acgbgbside_hs": ["*"], "CE7091": ["*"],  # penicillin G; HEPES and the S form
    "CE4810": ["*"], "M02758": ["*"],  # allose; the free base, not the lipid
    "arg__L": ["argininate", "L-argininate"], "arg__D": ["D-argininate"],  # laboratories mean argininic acid
    "leu__L": ["leucinate"],  # same: leucinic acid
    "lys__L": ["D-Lysine"],
    "inost": ["chiro-inositol", "D-chiro-inositol", "1D-chiro-inositol", "L-chiro-inositol", "1L-chiro-inositol"],
    "CE1918": ["5-Hydroxyindolacetic acid", "5-Hydroxyindolacetate", "5-Hydroxyindoacetic acid", "5-Hydroxyindole-acetic acid",
               "Hydroxyindoleacetic acid", "5-Hydroxy-3-indoleacetic acid", "5-Hydroxyindol", "5-Hydroxy-3-indole"],  # 5-HIAA
    "HC02195": ["Ursodeoxy cholic acid"], "tdechola": ["Deoxy cholate"],  # without taurine
    "phllqne": ["Phyllohydroquinone", "Vitamin K hydroquinone (phylloquinone)"],  # reduced form
    "cpppg1": ["Coproporphyrin I"], "cpppg3": ["Coproporphyrin III"],  # oxidised form
    "CE2705": ["4a-carbinolamine tetrahydrobiopterin"],
    "dhbpt": ["4a-Hydroxy-BH4", "1,3,5-Trihydroxybenzene anhydrate", "1,3,5-Trihydroxybenzene anhydrous",
              "Phloroglucinol 2-hydrate", "Phloroglucinol anhydrous"],  # HMDB's synonym list mixes compounds
    "asn__L": ["asp(-)"],
    "q10": ["Ubiquinone-1", "4-Ethyl-5-fluoropyrimidine"],
    "pchol2palm_hs": ["LPC(0:0/15:0)"],  # 15 carbons, not 16
}
# names given to another Recon3D entry. 6,7-dihydro names go to dhbpt (MetaNetX puts CHEBI:43120 there too). "Quinonoid"
# means the 6,7 form, but Recon3D's own reactions also call CE2705 that: these names are on both entries, so they need review
MOVED_NAMES = {
    "CE2705": ["Quinoid-dihydrobiopterin", "q-dihydrobiopterin", "q-H2BPT"],
    "dhbpt": ["(6R)-L-erythro-6,7-dihydrobiopterin", "quinonoid 6,7-dihydrobiopterin", "Quinonoid dihydrobiopterin",
              "L-erythro-q-Dihydrobiopterin", "q-BH2", "q-H2BPT", "quinonoid dihydro-(6H)-biopterin",
              "(6R)-2-amino-6-[(1R,2S)-1,2-dihydroxypropyl]-6,7-dihydro-4(1H)-pteridinone",
              "(6R)-2-amino-6-[(1R,2S)-1,2-dihydroxypropyl]-6,7-dihydropteridin-4(1H)-one",
              "(6R)-2-amino-6-[(1R,2S)-1,2-dihydroxypropyl]-7,8-dihydro-6H-pteridin-4-one",
              "(6R)-6-[(1R,2S)-1,2-dihydroxypropyl]-7,8-dihydro-6H-pterin"],
    "thbpt4acam": ["4a-Hydroxy-BH4", "4a-carbinolamine tetrahydrobiopterin"],
}
