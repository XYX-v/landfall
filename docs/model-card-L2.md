# Model card L2 — ligand-binding residue prediction

- model_version: `l2-small-0.4`
- data_version: `dd481ef19733c449`
- git_commit: `None`
- config: `configs/l2_small.yaml`
- trained_at: 2026-11-20T04:48:45+00:00

## Task
On AlphaFold models (no ligand in the input), predict which UniProt residues contact a small molecule. Labels are experimental PDB drug-like / organic-cofactor atoms within 5 Å, SIFTS-mapped. Sugars, metals, and crystallisation artifacts are excluded from the **main** label.

## External baselines and pocket summary (frozen test)
Numbers from `results/l2_external_baselines.json` and `results/l2_pocket_summary.json`. They do not replace `B2_gbdt` / `D_gnn` in `results/models/l2/metrics.json`.
- B1 fpocket residue AUROC/AUPRC: 0.7471292114374785 / 0.36049545244035613 (n=8374)
- B1 P2Rank residue AUROC/AUPRC: 0.6381483487006703 / 0.2483336213564984 (n=8197, 31/32 proteins)
- Landfall B2 residue AUROC/AUPRC: 0.7004395897481762 / 0.2249247712180983 — P2Rank AUPRC is higher
- Landfall pocket-level mean residue recall (top-N clusters): 0.091217; mean Top-20 hit 0.248864; mean ligand-center hit @ 4 Å: **0.0**
- P2Rank localization center-hit rate 0.083799 (9/31 proteins); fpocket 0.033149 (3/32)
- B0 conservation (panel-cluster Shannon occupancy on frozen test residues with homologs): AUROC/AUPRC 0.5046853146853147 / 0.10224537801193449 (n=1085) — `results/l2_b0_conservation.json`
- Metal stratum (local mmCIF, not merged into main labels): 7/32 test proteins, 79 metal-contact residues — `results/l2_metal_stratum.json`
- GNN was trained and is unused in the product; inner validation preferred GBDT. Pocket localization vs P2Rank was stopped (`docs/l2-localization-stop.md`).

## Split
Sequence-cluster hold-out. All residues of one UniProt stay on one side. Same as L1 clustering threshold.
{
  "train_symbols": [
    "ABL1",
    "BRAF",
    "EGFR",
    "HRAS",
    "IDH1",
    "KRAS",
    "O14757",
    "O15178",
    "O15530",
    "O43924",
    "O75164",
    "O75469",
    "P00338",
    "P00742",
    "P01850",
    "P01911",
    "P03372",
    "P04181",
    "P04746",
    "P05413",
    "P06239",
    "P06746",
    "P07711",
    "P09211",
    "P09467",
    "P0C024",
    "P11086",
    "P11309",
    "P11473",
    "P12004",
    "P14174",
    "P14867",
    "P15090",
    "P16083",
    "P16442",
    "P17612",
    "P18031",
    "P18507",
    "P19784",
    "P21802",
    "P22455",
    "P23946",
    "P24941",
    "P25774",
    "P27707",
    "P28072",
    "P28223",
    "P28482",
    "P28845",
    "P28907",
    "P29274",
    "P29373",
    "P30419",
    "P31153",
    "P31749",
    "P31947",
    "P35372",
    "P35998",
    "P37231",
    "P37840",
    "P39900",
    "P40337",
    "P42330",
    "P43220",
    "P43235",
    "P43686",
    "P45452",
    "P49773",
    "P50579",
    "P50613",
    "P52732",
    "P53779",
    "P55201",
    "P60709",
    "P61964",
    "P62195",
    "P62333",
    "P62826",
    "P63096",
    "P68363",
    "P68400",
    "P68871",
    "P69905",
    "P98170",
    "Q02750",
    "Q03181",
    "Q06187",
    "Q06609",
    "Q07817",
    "Q12866",
    "Q15119",
    "Q15562",
    "Q16539",
    "Q6P988",
    "Q7RTV0",
    "Q7Z4V5",
    "Q8N6T7",
    "Q92731",
    "Q92769",
    "Q92918",
    "Q95460",
    "Q96MU7",
    "Q9BY41",
    "Q9GZT9",
    "Q9H2K2",
    "Q9H7B4",
    "Q9H7Z6",
    "Q9H999",
    "Q9NYV4",
    "Q9NZQ7",
    "Q9UKK9",
    "Q9Y230",
    "Q9Y233",
    "Q9Y265",
    "Q9Y6E0",
    "TP53"
  ],
  "test_symbols": [
    "O14965",
    "O43570",
    "O60674",
    "O95989",
    "P00915",
    "P00918",
    "P02766",
    "P04629",
    "P06730",
    "P07550",
    "P10415",
    "P15121",
    "P19793",
    "P22102",
    "P28074",
    "P30405",
    "P41182",
    "P48730",
    "P49759",
    "P50120",
    "P51449",
    "P52333",
    "P53355",
    "P63000",
    "Q07699",
    "Q08345",
    "Q460N3",
    "Q8IXJ6",
    "Q92835",
    "Q99436",
    "Q9UNA4",
    "Q9Y253"
  ],
  "clusters": {
    "c01": [
      "P17980",
      "P35998",
      "P62191",
      "P62195",
      "P62333"
    ],
    "c02": [
      "P07711",
      "P25774",
      "P43235"
    ],
    "c03": [
      "P37231",
      "Q03181",
      "Q07869"
    ],
    "c04": [
      "HRAS",
      "KRAS"
    ],
    "c05": [
      "O60674",
      "P52333"
    ],
    "c06": [
      "P00915",
      "P00918"
    ],
    "c07": [
      "P03372",
      "Q92731"
    ],
    "c08": [
      "P05413",
      "P15090"
    ],
    "c09": [
      "P09471",
      "P63096"
    ],
    "c10": [
      "P19784",
      "P68400"
    ],
    "c100": [
      "P20618"
    ],
    "c101": [
      "P22102"
    ],
    "c102": [
      "P23396"
    ],
    "c103": [
      "P23946"
    ],
    "c104": [
      "P24941"
    ],
    "c105": [
      "P25398"
    ],
    "c106": [
      "P25440"
    ],
    "c107": [
      "P25786"
    ],
    "c108": [
      "P25787"
    ],
    "c109": [
      "P25788"
    ],
    "c11": [
      "P21802",
      "P22455"
    ],
    "c110": [
      "P25789"
    ],
    "c111": [
      "P26373"
    ],
    "c112": [
      "P27707"
    ],
    "c113": [
      "P28066"
    ],
    "c114": [
      "P28070"
    ],
    "c115": [
      "P28072"
    ],
    "c116": [
      "P28074"
    ],
    "c117": [
      "P28223"
    ],
    "c118": [
      "P28472"
    ],
    "c119": [
      "P28482"
    ],
    "c12": [
      "P27635",
      "Q96L21"
    ],
    "c120": [
      "P28845"
    ],
    "c121": [
      "P28907"
    ],
    "c122": [
      "P29274"
    ],
    "c123": [
      "P29373"
    ],
    "c124": [
      "P30050"
    ],
    "c125": [
      "P30419"
    ],
    "c126": [
      "P31153"
    ],
    "c127": [
      "P31749"
    ],
    "c128": [
      "P31947"
    ],
    "c129": [
      "P32969"
    ],
    "c13": [
      "P29474",
      "P29475"
    ],
    "c130": [
      "P33981"
    ],
    "c131": [
      "P35268"
    ],
    "c132": [
      "P35372"
    ],
    "c133": [
      "P36578"
    ],
    "c134": [
      "P36639"
    ],
    "c135": [
      "P37840"
    ],
    "c136": [
      "P39019"
    ],
    "c137": [
      "P39023"
    ],
    "c138": [
      "P39900"
    ],
    "c139": [
      "P40337"
    ],
    "c14": [
      "P30405",
      "P62937"
    ],
    "c140": [
      "P40429"
    ],
    "c141": [
      "P41182"
    ],
    "c142": [
      "P42330"
    ],
    "c143": [
      "P42677"
    ],
    "c144": [
      "P42766"
    ],
    "c145": [
      "P43220"
    ],
    "c146": [
      "P43490"
    ],
    "c147": [
      "P43686"
    ],
    "c148": [
      "P45452"
    ],
    "c149": [
      "P46776"
    ],
    "c15": [
      "P61586",
      "P63000"
    ],
    "c150": [
      "P46777"
    ],
    "c151": [
      "P46778"
    ],
    "c152": [
      "P46779"
    ],
    "c153": [
      "P46781"
    ],
    "c154": [
      "P46782"
    ],
    "c155": [
      "P46783"
    ],
    "c156": [
      "P47914"
    ],
    "c157": [
      "P48556"
    ],
    "c158": [
      "P48730"
    ],
    "c159": [
      "P49207"
    ],
    "c16": [
      "P62942",
      "P68106"
    ],
    "c160": [
      "P49366"
    ],
    "c161": [
      "P49406"
    ],
    "c162": [
      "P49720"
    ],
    "c163": [
      "P49721"
    ],
    "c164": [
      "P49759"
    ],
    "c165": [
      "P49773"
    ],
    "c166": [
      "P49841"
    ],
    "c167": [
      "P50120"
    ],
    "c168": [
      "P50579"
    ],
    "c169": [
      "P50613"
    ],
    "c17": [
      "P62979",
      "P62987"
    ],
    "c170": [
      "P50914"
    ],
    "c171": [
      "P51398"
    ],
    "c172": [
      "P51449"
    ],
    "c173": [
      "P51665"
    ],
    "c174": [
      "P51946"
    ],
    "c175": [
      "P51948"
    ],
    "c176": [
      "P52732"
    ],
    "c177": [
      "P52815"
    ],
    "c178": [
      "P53355"
    ],
    "c179": [
      "P53779"
    ],
    "c18": [
      "ABL1"
    ],
    "c180": [
      "P55036"
    ],
    "c181": [
      "P55201"
    ],
    "c182": [
      "P56537"
    ],
    "c183": [
      "P60709"
    ],
    "c184": [
      "P60866"
    ],
    "c185": [
      "P60900"
    ],
    "c186": [
      "P61247"
    ],
    "c187": [
      "P61254"
    ],
    "c188": [
      "P61313"
    ],
    "c189": [
      "P61353"
    ],
    "c19": [
      "BRAF"
    ],
    "c190": [
      "P61513"
    ],
    "c191": [
      "P61769"
    ],
    "c192": [
      "P61927"
    ],
    "c193": [
      "P61964"
    ],
    "c194": [
      "P62081"
    ],
    "c195": [
      "P62241"
    ],
    "c196": [
      "P62244"
    ],
    "c197": [
      "P62249"
    ],
    "c198": [
      "P62263"
    ],
    "c199": [
      "P62266"
    ],
    "c20": [
      "EGFR"
    ],
    "c200": [
      "P62269"
    ],
    "c201": [
      "P62277"
    ],
    "c202": [
      "P62280"
    ],
    "c203": [
      "P62304"
    ],
    "c204": [
      "P62306"
    ],
    "c205": [
      "P62314"
    ],
    "c206": [
      "P62316"
    ],
    "c207": [
      "P62318"
    ],
    "c208": [
      "P62424"
    ],
    "c209": [
      "P62701"
    ],
    "c21": [
      "IDH1"
    ],
    "c210": [
      "P62750"
    ],
    "c211": [
      "P62753"
    ],
    "c212": [
      "P62805"
    ],
    "c213": [
      "P62826"
    ],
    "c214": [
      "P62829"
    ],
    "c215": [
      "P62841"
    ],
    "c216": [
      "P62847"
    ],
    "c217": [
      "P62851"
    ],
    "c218": [
      "P62854"
    ],
    "c219": [
      "P62873"
    ],
    "c22": [
      "O00231"
    ],
    "c220": [
      "P62888"
    ],
    "c221": [
      "P62899"
    ],
    "c222": [
      "P62910"
    ],
    "c223": [
      "P62913"
    ],
    "c224": [
      "P62917"
    ],
    "c225": [
      "P63220"
    ],
    "c226": [
      "P63244"
    ],
    "c227": [
      "P68363"
    ],
    "c228": [
      "P68871"
    ],
    "c229": [
      "P69905"
    ],
    "c23": [
      "O00232"
    ],
    "c230": [
      "P82650"
    ],
    "c231": [
      "P82663"
    ],
    "c232": [
      "P82664"
    ],
    "c233": [
      "P82673"
    ],
    "c234": [
      "P82675"
    ],
    "c235": [
      "P82912"
    ],
    "c236": [
      "P82914"
    ],
    "c237": [
      "P82921"
    ],
    "c238": [
      "P82930"
    ],
    "c239": [
      "P82932"
    ],
    "c24": [
      "O00487"
    ],
    "c240": [
      "P82933"
    ],
    "c241": [
      "P83731"
    ],
    "c242": [
      "P83881"
    ],
    "c243": [
      "P84098"
    ],
    "c244": [
      "P98170"
    ],
    "c245": [
      "Q00987"
    ],
    "c246": [
      "Q02127"
    ],
    "c247": [
      "Q02543"
    ],
    "c248": [
      "Q02750"
    ],
    "c249": [
      "Q02878"
    ],
    "c25": [
      "O14561"
    ],
    "c250": [
      "Q04771"
    ],
    "c251": [
      "Q06187"
    ],
    "c252": [
      "Q06609"
    ],
    "c253": [
      "Q07020"
    ],
    "c254": [
      "Q07699"
    ],
    "c255": [
      "Q07817"
    ],
    "c256": [
      "Q07820"
    ],
    "c257": [
      "Q08345"
    ],
    "c258": [
      "Q12866"
    ],
    "c259": [
      "Q13084"
    ],
    "c26": [
      "O14757"
    ],
    "c260": [
      "Q13405"
    ],
    "c261": [
      "Q13451"
    ],
    "c262": [
      "Q13526"
    ],
    "c263": [
      "Q13627"
    ],
    "c264": [
      "Q13888"
    ],
    "c265": [
      "Q13889"
    ],
    "c266": [
      "Q14197"
    ],
    "c267": [
      "Q15008"
    ],
    "c268": [
      "Q15119"
    ],
    "c269": [
      "Q15369"
    ],
    "c27": [
      "O14775"
    ],
    "c270": [
      "Q15370"
    ],
    "c271": [
      "Q15562"
    ],
    "c272": [
      "Q16539"
    ],
    "c273": [
      "Q16540"
    ],
    "c274": [
      "Q460N3"
    ],
    "c275": [
      "Q4U2R6"
    ],
    "c276": [
      "Q5T653"
    ],
    "c277": [
      "Q6P161"
    ],
    "c278": [
      "Q6P1L8"
    ],
    "c279": [
      "Q6P988"
    ],
    "c28": [
      "O14818"
    ],
    "c280": [
      "Q7RTV0"
    ],
    "c281": [
      "Q7Z2W9"
    ],
    "c282": [
      "Q7Z4V5"
    ],
    "c283": [
      "Q7Z7F7"
    ],
    "c284": [
      "Q7Z7H8"
    ],
    "c285": [
      "Q86TS9"
    ],
    "c286": [
      "Q86WV6"
    ],
    "c287": [
      "Q8IXJ6"
    ],
    "c288": [
      "Q8IXM3"
    ],
    "c289": [
      "Q8N5N7"
    ],
    "c29": [
      "O14965"
    ],
    "c290": [
      "Q8N6T7"
    ],
    "c291": [
      "Q8N884"
    ],
    "c292": [
      "Q8N983"
    ],
    "c293": [
      "Q8TAE8"
    ],
    "c294": [
      "Q8TCC3"
    ],
    "c295": [
      "Q92552"
    ],
    "c296": [
      "Q92665"
    ],
    "c297": [
      "Q92759"
    ],
    "c298": [
      "Q92769"
    ],
    "c299": [
      "Q92835"
    ],
    "c30": [
      "O15178"
    ],
    "c300": [
      "Q92918"
    ],
    "c301": [
      "Q95460"
    ],
    "c302": [
      "Q96A35"
    ],
    "c303": [
      "Q96BP2"
    ],
    "c304": [
      "Q96DI7"
    ],
    "c305": [
      "Q96DV4"
    ],
    "c306": [
      "Q96EL2"
    ],
    "c307": [
      "Q96EL3"
    ],
    "c308": [
      "Q96GC5"
    ],
    "c309": [
      "Q96MU7"
    ],
    "c31": [
      "O15235"
    ],
    "c310": [
      "Q96RI1"
    ],
    "c311": [
      "Q96SW2"
    ],
    "c312": [
      "Q99436"
    ],
    "c313": [
      "Q9BQ48"
    ],
    "c314": [
      "Q9BQA1"
    ],
    "c315": [
      "Q9BQC6"
    ],
    "c316": [
      "Q9BRJ2"
    ],
    "c317": [
      "Q9BVC4"
    ],
    "c318": [
      "Q9BWJ5"
    ],
    "c319": [
      "Q9BY41"
    ],
    "c32": [
      "O15530"
    ],
    "c320": [
      "Q9BYC8"
    ],
    "c321": [
      "Q9BYC9"
    ],
    "c322": [
      "Q9BYD1"
    ],
    "c323": [
      "Q9BYD2"
    ],
    "c324": [
      "Q9BYD3"
    ],
    "c325": [
      "Q9BYN8"
    ],
    "c326": [
      "Q9BZE1"
    ],
    "c327": [
      "Q9GZT9"
    ],
    "c328": [
      "Q9H0U6"
    ],
    "c329": [
      "Q9H2K2"
    ],
    "c33": [
      "O43570"
    ],
    "c330": [
      "Q9H2W6"
    ],
    "c331": [
      "Q9H7B4"
    ],
    "c332": [
      "Q9H7Z6"
    ],
    "c333": [
      "Q9H999"
    ],
    "c334": [
      "Q9H9J2"
    ],
    "c335": [
      "Q9HCE5"
    ],
    "c336": [
      "Q9HD33"
    ],
    "c337": [
      "Q9NP87"
    ],
    "c338": [
      "Q9NP92"
    ],
    "c339": [
      "Q9NQ50"
    ],
    "c34": [
      "O43924"
    ],
    "c340": [
      "Q9NRX2"
    ],
    "c341": [
      "Q9NVS2"
    ],
    "c342": [
      "Q9NWT8"
    ],
    "c343": [
      "Q9NWU5"
    ],
    "c344": [
      "Q9NWZ3"
    ],
    "c345": [
      "Q9NX20"
    ],
    "c346": [
      "Q9NYK5"
    ],
    "c347": [
      "Q9NYV4"
    ],
    "c348": [
      "Q9NZE8"
    ],
    "c349": [
      "Q9NZQ7"
    ],
    "c35": [
      "O60783"
    ],
    "c350": [
      "Q9P013"
    ],
    "c351": [
      "Q9P015"
    ],
    "c352": [
      "Q9P0J6"
    ],
    "c353": [
      "Q9P0M9"
    ],
    "c354": [
      "Q9UHA3"
    ],
    "c355": [
      "Q9UKK9"
    ],
    "c356": [
      "Q9UKL0"
    ],
    "c357": [
      "Q9UNA4"
    ],
    "c358": [
      "Q9UNM6"
    ],
    "c359": [
      "Q9Y230"
    ],
    "c36": [
      "O75164"
    ],
    "c360": [
      "Q9Y233"
    ],
    "c361": [
      "Q9Y253"
    ],
    "c362": [
      "Q9Y265"
    ],
    "c363": [
      "Q9Y291"
    ],
    "c364": [
      "Q9Y2Q9"
    ],
    "c365": [
      "Q9Y2R5"
    ],
    "c366": [
      "Q9Y2R9"
    ],
    "c367": [
      "Q9Y399"
    ],
    "c368": [
      "Q9Y3B7"
    ],
    "c369": [
      "Q9Y3D3"
    ],
    "c37": [
      "O75469"
    ],
    "c370": [
      "Q9Y3D5"
    ],
    "c371": [
      "Q9Y3D9"
    ],
    "c372": [
      "Q9Y3U8"
    ],
    "c373": [
      "Q9Y676"
    ],
    "c374": [
      "Q9Y6E0"
    ],
    "c375": [
      "Q9Y6G3"
    ],
    "c376": [
      "TP53"
    ],
    "c38": [
      "O75530"
    ],
    "c39": [
      "O75909"
    ],
    "c40": [
      "O95989"
    ],
    "c41": [
      "P00338"
    ],
    "c42": [
      "P00374"
    ],
    "c43": [
      "P00742"
    ],
    "c44": [
      "P00749"
    ],
    "c45": [
      "P00797"
    ],
    "c46": [
      "P01730"
    ],
    "c47": [
      "P01834"
    ],
    "c48": [
      "P01848"
    ],
    "c49": [
      "P01850"
    ],
    "c50": [
      "P01857"
    ],
    "c51": [
      "P01903"
    ],
    "c52": [
      "P01911"
    ],
    "c53": [
      "P02766"
    ],
    "c54": [
      "P04181"
    ],
    "c55": [
      "P04629"
    ],
    "c56": [
      "P04746"
    ],
    "c57": [
      "P05388"
    ],
    "c58": [
      "P06239"
    ],
    "c59": [
      "P06730"
    ],
    "c60": [
      "P06746"
    ],
    "c61": [
      "P07550"
    ],
    "c62": [
      "P08579"
    ],
    "c63": [
      "P08684"
    ],
    "c64": [
      "P08708"
    ],
    "c65": [
      "P08709"
    ],
    "c66": [
      "P08865"
    ],
    "c67": [
      "P09001"
    ],
    "c68": [
      "P09211"
    ],
    "c69": [
      "P09467"
    ],
    "c70": [
      "P09661"
    ],
    "c71": [
      "P0C024"
    ],
    "c72": [
      "P0DP23"
    ],
    "c73": [
      "P10275"
    ],
    "c74": [
      "P10415"
    ],
    "c75": [
      "P11086"
    ],
    "c76": [
      "P11172"
    ],
    "c77": [
      "P11309"
    ],
    "c78": [
      "P11473"
    ],
    "c79": [
      "P12004"
    ],
    "c80": [
      "P13984"
    ],
    "c81": [
      "P14174"
    ],
    "c82": [
      "P14324"
    ],
    "c83": [
      "P14678"
    ],
    "c84": [
      "P14867"
    ],
    "c85": [
      "P14902"
    ],
    "c86": [
      "P15121"
    ],
    "c87": [
      "P15880"
    ],
    "c88": [
      "P16083"
    ],
    "c89": [
      "P16442"
    ],
    "c90": [
      "P17612"
    ],
    "c91": [
      "P17931"
    ],
    "c92": [
      "P18031"
    ],
    "c93": [
      "P18077"
    ],
    "c94": [
      "P18124"
    ],
    "c95": [
      "P18507"
    ],
    "c96": [
      "P18621"
    ],
    "c97": [
      "P19793"
    ],
    "c98": [
      "P20226"
    ],
    "c99": [
      "P20248"
    ]
  }
}

## Test (once)
{
  "B0_pocketness": {
    "n": 8374,
    "n_pos": 830,
    "n_neg": 7544,
    "auroc": 0.5278011569075878,
    "auprc": 0.11528221124975409,
    "auroc_ci": [
      0.5056418521828042,
      0.5509872536457405
    ],
    "auprc_ci": [
      0.1054074319541303,
      0.12740191701055853
    ],
    "n_boot": 200
  },
  "B0_cleft": {
    "n": 8374,
    "n_pos": 830,
    "n_neg": 7544,
    "auroc": 0.4680476944895169,
    "auprc": 0.11133927591065915,
    "auroc_ci": [
      0.44876932171235623,
      0.48626624639675076
    ],
    "auprc_ci": [
      0.09703575948556459,
      0.12832946626093555
    ],
    "n_boot": 200
  },
  "B1_fpocket": {
    "n": 0,
    "n_pos": 0,
    "n_neg": 0,
    "auroc": null,
    "auprc": null,
    "auroc_ci": null,
    "auprc_ci": null,
    "n_boot": 0
  },
  "B1_p2rank": {
    "n": 0,
    "n_pos": 0,
    "n_neg": 0,
    "auroc": null,
    "auprc": null,
    "auroc_ci": null,
    "auprc_ci": null,
    "n_boot": 0
  },
  "B2_gbdt": {
    "n": 8374,
    "n_pos": 830,
    "n_neg": 7544,
    "auroc": 0.7004395897481762,
    "auprc": 0.2249247712180983,
    "auroc_ci": [
      0.6813614996415928,
      0.719093019193341
    ],
    "auprc_ci": [
      0.20041022779594406,
      0.2526391431687801
    ],
    "n_boot": 200
  },
  "D_gnn": {
    "n": 8374,
    "n_pos": 830,
    "n_neg": 7544,
    "auroc": 0.693300268944282,
    "auprc": 0.18279284515774027,
    "auroc_ci": [
      0.6750671684727841,
      0.7127822314728739
    ],
    "auprc_ci": [
      0.1657844497978055,
      0.20278627458241064
    ],
    "n_boot": 200
  },
  "B2_gbdt_no_evo": {
    "n": 8374,
    "n_pos": 830,
    "n_neg": 7544,
    "auroc": 0.7165151592584548,
    "auprc": 0.24824903358794104
  },
  "B2_gbdt_ligand_only": {
    "n": 8374,
    "n_pos": 735,
    "n_neg": 7639,
    "auroc": 0.7006108111525798,
    "auprc": 0.22179853204335437
  },
  "product_model": "B2_gbdt",
  "inner_val": "{\"hold_cluster\": \"c01\", \"ranked\": [[\"B2_gbdt\", 0.22566581011768908], [\"D_gnn\", 0.21689346674249207], [\"B0_pocketness\", 0.10705638963721867], [\"B0_cleft\", 0.06251079145132848]]}",
  "pocket_recall": [
    {
      "symbol": "O14965",
      "n_pred_pockets": 14,
      "used": "p_gbdt",
      "top20_hit": 0.36,
      "center_hit_4A": {
        "n_ligand_centers": 2,
        "n_pred_topn": 3,
        "n_hit": 0,
        "radius_angstrom": 4.0,
        "top_n": 3,
        "hit_rate": 0.0
      },
      "n_experimental_residues": 25,
      "n_predicted_residues_topn": 7,
      "n_overlap": 3,
      "top_n": 3,
      "recall": 0.12
    },
    {
      "symbol": "O43570",
      "n_pred_pockets": 15,
      "used": "p_gbdt",
      "top20_hit": 0.285714,
      "center_hit_4A": {
        "n_ligand_centers": 4,
        "n_pred_topn": 3,
        "n_hit": 0,
        "radius_angstrom": 4.0,
        "top_n": 3,
        "hit_rate": 0.0
      },
      "n_experimental_residues": 21,
      "n_predicted_residues_topn": 8,
      "n_overlap": 3,
      "top_n": 3,
      "recall": 0.142857
    },
    {
      "symbol": "O60674",
      "n_pred_pockets": 8,
      "used": "p_gbdt",
      "top20_hit": 0.0,
      "center_hit_4A": {
        "n_ligand_centers": 4,
        "n_pred_topn": 3,
        "n_hit": 0,
        "radius_angstrom": 4.0,
        "top_n": 3,
        "hit_rate": 0.0
      },
      "n_experimental_residues": 32,
      "n_predicted_residues_topn": 4,
      "n_overlap": 0,
      "top_n": 3,
      "recall": 0.0
    },
    {
      "symbol": "O95989",
      "n_pred_pockets": 7,
      "used": "p_gbdt",
      "top20_hit": 0.388889,
      "center_hit_4A": {
        "n_ligand_centers": 2,
        "n_pred_topn": 3,
        "n_hit": 0,
        "radius_angstrom": 4.0,
        "top_n": 3,
        "hit_rate": 0.0
      },
      "n_experimental_residues": 18,
      "n_predicted_residues_topn": 8,
      "n_overlap": 3,
      "top_n": 3,
      "recall": 0.166667
    },
    {
      "symbol": "P00915",
      "n_pred_pockets": 10,
      "used": "p_gbdt",
      "top20_hit": 0.333333,
      "center_hit_4A": {
        "n_ligand_centers": 8,
        "n_pred_topn": 3,
        "n_hit": 0,
        "radius_angstrom": 4.0,
        "top_n": 3,
        "hit_rate": 0.0
      },
      "n_experimental_residues": 36,
      "n_predicted_residues_topn": 6,
      "n_overlap": 5,
      "top_n": 3,
      "recall": 0.138889
    },
    {
      "symbol": "P00918",
      "n_pred_pockets": 11,
      "used": "p_gbdt",
      "top20_hit": 0.444444,
      "center_hit_4A": {
        "n_ligand_centers": 2,
        "n_pred_topn": 3,
        "n_hit": 0,
        "radius_angstrom": 4.0,
        "top_n": 3,
        "hit_rate": 0.0
      },
      "n_experimental_residues": 18,
      "n_predicted_residues_topn": 3,
      "n_overlap": 0,
      "top_n": 3,
      "recall": 0.0
    },
    {
      "symbol": "P02766",
      "n_pred_pockets": 7,
      "used": "p_gbdt",
      "top20_hit": 0.538462,
      "center_hit_4A": {
        "n_ligand_centers": 4,
        "n_pred_topn": 3,
        "n_hit": 0,
        "radius_angstrom": 4.0,
        "top_n": 3,
        "hit_rate": 0.0
      },
      "n_experimental_residues": 13,
      "n_predicted_residues_topn": 6,
      "n_overlap": 0,
      "top_n": 3,
      "recall": 0.0
    },
    {
      "symbol": "P04629",
      "n_pred_pockets": 18,
      "used": "p_gbdt",
      "top20_hit": 0.090909,
      "center_hit_4A": {
        "n_ligand_centers": 4,
        "n_pred_topn": 3,
        "n_hit": 0,
        "radius_angstrom": 4.0,
        "top_n": 3,
        "hit_rate": 0.0
      },
      "n_experimental_residues": 44,
      "n_predicted_residues_topn": 5,
      "n_overlap": 0,
      "top_n": 3,
      "recall": 0.0
    },
    {
      "symbol": "P06730",
      "n_pred_pockets": 12,
      "used": "p_gbdt",
      "top20_hit": 0.190476,
      "center_hit_4A": {
        "n_ligand_centers": 2,
        "n_pred_topn": 3,
        "n_hit": 0,
        "radius_angstrom": 4.0,
        "top_n": 3,
        "hit_rate": 0.0
      },
      "n_experimental_residues": 21,
      "n_predicted_residues_topn": 4,
      "n_overlap": 1,
      "top_n": 3,
      "recall": 0.047619
    },
    {
      "symbol": "P07550",
      "n_pred_pockets": 15,
      "used": "p_gbdt",
      "top20_hit": 0.166667,
      "center_hit_4A": {
        "n_ligand_centers": 3,
        "n_pred_topn": 3,
        "n_hit": 0,
        "radius_angstrom": 4.0,
        "top_n": 3,
        "hit_rate": 0.0
      },
      "n_experimental_residues": 18,
      "n_predicted_residues_topn": 8,
      "n_overlap": 0,
      "top_n": 3,
      "recall": 0.0
    },
    {
      "symbol": "P10415",
      "n_pred_pockets": 10,
      "used": "p_gbdt",
      "top20_hit": 0.269231,
      "center_hit_4A": {
        "n_ligand_centers": 4,
        "n_pred_topn": 3,
        "n_hit": 0,
        "radius_angstrom": 4.0,
        "top_n": 3,
        "hit_rate": 0.0
      },
      "n_experimental_residues": 26,
      "n_predicted_residues_topn": 5,
      "n_overlap": 4,
      "top_n": 3,
      "recall": 0.153846
    },
    {
      "symbol": "P15121",
      "n_pred_pockets": 13,
      "used": "p_gbdt",
      "top20_hit": 0.288889,
      "center_hit_4A": {
        "n_ligand_centers": 4,
        "n_pred_topn": 3,
        "n_hit": 0,
        "radius_angstrom": 4.0,
        "top_n": 3,
        "hit_rate": 0.0
      },
      "n_experimental_residues": 45,
      "n_predicted_residues_topn": 3,
      "n_overlap": 2,
      "top_n": 3,
      "recall": 0.044444
    },
    {
      "symbol": "P19793",
      "n_pred_pockets": 16,
      "used": "p_gbdt",
      "top20_hit": 0.04,
      "center_hit_4A": {
        "n_ligand_centers": 4,
        "n_pred_topn": 3,
        "n_hit": 0,
        "radius_angstrom": 4.0,
        "top_n": 3,
        "hit_rate": 0.0
      },
      "n_experimental_residues": 25,
      "n_predicted_residues_topn": 7,
      "n_overlap": 0,
      "top_n": 3,
      "recall": 0.0
    },
    {
      "symbol": "P22102",
      "n_pred_pockets": 25,
      "used": "p_gbdt",
      "top20_hit": 0.025,
      "center_hit_4A": {
        "n_ligand_centers": 4,
        "n_pred_topn": 3,
        "n_hit": 0,
        "radius_angstrom": 4.0,
        "top_n": 3,
        "hit_rate": 0.0
      },
      "n_experimental_residues": 40,
      "n_predicted_residues_topn": 11,
      "n_overlap": 0,
      "top_n": 3,
      "recall": 0.0
    },
    {
      "symbol": "P28074",
      "n_pred_pockets": 7,
      "used": "p_gbdt",
      "top20_hit": 0.5,
      "center_hit_4A": {
        "n_ligand_centers": 6,
        "n_pred_topn": 3,
        "n_hit": 0,
        "radius_angstrom": 4.0,
        "top_n": 3,
        "hit_rate": 0.0
      },
      "n_experimental_residues": 16,
      "n_predicted_residues_topn": 10,
      "n_overlap": 4,
      "top_n": 3,
      "recall": 0.25
    },
    {
      "symbol": "P30405",
      "n_pred_pockets": 9,
      "used": "p_gbdt",
      "top20_hit": 0.178571,
      "center_hit_4A": {
        "n_ligand_centers": 3,
        "n_pred_topn": 3,
        "n_hit": 0,
        "radius_angstrom": 4.0,
        "top_n": 3,
        "hit_rate": 0.0
      },
      "n_experimental_residues": 28,
      "n_predicted_residues_topn": 6,
      "n_overlap": 5,
      "top_n": 3,
      "recall": 0.178571
    },
    {
      "symbol": "P41182",
      "n_pred_pockets": 11,
      "used": "p_gbdt",
      "top20_hit": 0.25,
      "center_hit_4A": {
        "n_ligand_centers": 13,
        "n_pred_topn": 3,
        "n_hit": 0,
        "radius_angstrom": 4.0,
        "top_n": 3,
        "hit_rate": 0.0
      },
      "n_experimental_residues": 52,
      "n_predicted_residues_topn": 4,
      "n_overlap": 2,
      "top_n": 3,
      "recall": 0.038462
    },
    {
      "symbol": "P48730",
      "n_pred_pockets": 16,
      "used": "p_gbdt",
      "top20_hit": 0.392857,
      "center_hit_4A": {
        "n_ligand_centers": 6,
        "n_pred_topn": 3,
        "n_hit": 0,
        "radius_angstrom": 4.0,
        "top_n": 3,
        "hit_rate": 0.0
      },
      "n_experimental_residues": 28,
      "n_predicted_residues_topn": 8,
      "n_overlap": 6,
      "top_n": 3,
      "recall": 0.214286
    },
    {
      "symbol": "P49759",
      "n_pred_pockets": 14,
      "used": "p_gbdt",
      "top20_hit": 0.4,
      "center_hit_4A": {
        "n_ligand_centers": 4,
        "n_pred_topn": 3,
        "n_hit": 0,
        "radius_angstrom": 4.0,
        "top_n": 3,
        "hit_rate": 0.0
      },
      "n_experimental_residues": 25,
      "n_predicted_residues_topn": 5,
      "n_overlap": 2,
      "top_n": 3,
      "recall": 0.08
    },
    {
      "symbol": "P50120",
      "n_pred_pockets": 4,
      "used": "p_gbdt",
      "top20_hit": 0.4,
      "center_hit_4A": {
        "n_ligand_centers": 4,
        "n_pred_topn": 3,
        "n_hit": 0,
        "radius_angstrom": 4.0,
        "top_n": 3,
        "hit_rate": 0.0
      },
      "n_experimental_residues": 30,
      "n_predicted_residues_topn": 12,
      "n_overlap": 7,
      "top_n": 3,
      "recall": 0.233333
    },
    {
      "symbol": "P51449",
      "n_pred_pockets": 10,
      "used": "p_gbdt",
      "top20_hit": 0.129032,
      "center_hit_4A": {
        "n_ligand_centers": 3,
        "n_pred_topn": 3,
        "n_hit": 0,
        "radius_angstrom": 4.0,
        "top_n": 3,
        "hit_rate": 0.0
      },
      "n_experimental_residues": 31,
      "n_predicted_residues_topn": 7,
      "n_overlap": 0,
      "top_n": 3,
      "recall": 0.0
    },
    {
      "symbol": "P52333",
      "n_pred_pockets": 11,
      "used": "p_gbdt",
      "top20_hit": 0.208333,
      "center_hit_4A": {
        "n_ligand_centers": 2,
        "n_pred_topn": 3,
        "n_hit": 0,
        "radius_angstrom": 4.0,
        "top_n": 3,
        "hit_rate": 0.0
      },
      "n_experimental_residues": 24,
      "n_predicted_residues_topn": 12,
      "n_overlap": 2,
      "top_n": 3,
      "recall": 0.083333
    },
    {
      "symbol": "P53355",
      "n_pred_pockets": 12,
      "used": "p_gbdt",
      "top20_hit": 0.083333,
      "center_hit_4A": {
        "n_ligand_centers": 2,
        "n_pred_topn": 3,
        "n_hit": 0,
        "radius_angstrom": 4.0,
        "top_n": 3,
        "hit_rate": 0.0
      },
      "n_experimental_residues": 24,
      "n_predicted_residues_topn": 6,
      "n_overlap": 0,
      "top_n": 3,
      "recall": 0.0
    },
    {
      "symbol": "P63000",
      "n_pred_pockets": 8,
      "used": "p_gbdt",
      "top20_hit": 0.4,
      "center_hit_4A": {
        "n_ligand_centers": 2,
        "n_pred_topn": 3,
        "n_hit": 0,
        "radius_angstrom": 4.0,
        "top_n": 3,
        "hit_rate": 0.0
      },
      "n_experimental_residues": 20,
      "n_predicted_residues_topn": 9,
      "n_overlap": 7,
      "top_n": 3,
      "recall": 0.35
    },
    {
      "symbol": "Q07699",
      "n_pred_pockets": 9,
      "used": "p_gbdt",
      "top20_hit": 0.0,
      "center_hit_4A": {
        "n_ligand_centers": 60,
        "n_pred_topn": 3,
        "n_hit": 0,
        "radius_angstrom": 4.0,
        "top_n": 3,
        "hit_rate": 0.0
      },
      "n_experimental_residues": 10,
      "n_predicted_residues_topn": 10,
      "n_overlap": 0,
      "top_n": 3,
      "recall": 0.0
    },
    {
      "symbol": "Q08345",
      "n_pred_pockets": 18,
      "used": "p_gbdt",
      "top20_hit": 0.103448,
      "center_hit_4A": {
        "n_ligand_centers": 2,
        "n_pred_topn": 3,
        "n_hit": 0,
        "radius_angstrom": 4.0,
        "top_n": 3,
        "hit_rate": 0.0
      },
      "n_experimental_residues": 29,
      "n_predicted_residues_topn": 4,
      "n_overlap": 1,
      "top_n": 3,
      "recall": 0.034483
    },
    {
      "symbol": "Q460N3",
      "n_pred_pockets": 8,
      "used": "p_gbdt",
      "top20_hit": 0.0,
      "center_hit_4A": {
        "n_ligand_centers": 5,
        "n_pred_topn": 3,
        "n_hit": 0,
        "radius_angstrom": 4.0,
        "top_n": 3,
        "hit_rate": 0.0
      },
      "n_experimental_residues": 21,
      "n_predicted_residues_topn": 9,
      "n_overlap": 0,
      "top_n": 3,
      "recall": 0.0
    },
    {
      "symbol": "Q8IXJ6",
      "n_pred_pockets": 11,
      "used": "p_gbdt",
      "top20_hit": 0.363636,
      "center_hit_4A": {
        "n_ligand_centers": 4,
        "n_pred_topn": 3,
        "n_hit": 0,
        "radius_angstrom": 4.0,
        "top_n": 3,
        "hit_rate": 0.0
      },
      "n_experimental_residues": 33,
      "n_predicted_residues_topn": 14,
      "n_overlap": 9,
      "top_n": 3,
      "recall": 0.272727
    },
    {
      "symbol": "Q92835",
      "n_pred_pockets": 25,
      "used": "p_gbdt",
      "top20_hit": 0.058824,
      "center_hit_4A": {
        "n_ligand_centers": 2,
        "n_pred_topn": 3,
        "n_hit": 0,
        "radius_angstrom": 4.0,
        "top_n": 3,
        "hit_rate": 0.0
      },
      "n_experimental_residues": 17,
      "n_predicted_residues_topn": 7,
      "n_overlap": 1,
      "top_n": 3,
      "recall": 0.058824
    },
    {
      "symbol": "Q99436",
      "n_pred_pockets": 12,
      "used": "p_gbdt",
      "top20_hit": 0.454545,
      "center_hit_4A": {
        "n_ligand_centers": 6,
        "n_pred_topn": 3,
        "n_hit": 0,
        "radius_angstrom": 4.0,
        "top_n": 3,
        "hit_rate": 0.0
      },
      "n_experimental_residues": 22,
      "n_predicted_residues_topn": 8,
      "n_overlap": 5,
      "top_n": 3,
      "recall": 0.227273
    },
    {
      "symbol": "Q9UNA4",
      "n_pred_pockets": 19,
      "used": "p_gbdt",
      "top20_hit": 0.285714,
      "center_hit_4A": {
        "n_ligand_centers": 2,
        "n_pred_topn": 3,
        "n_hit": 0,
        "radius_angstrom": 4.0,
        "top_n": 3,
        "hit_rate": 0.0
      },
      "n_experimental_residues": 14,
      "n_predicted_residues_topn": 4,
      "n_overlap": 0,
      "top_n": 3,
      "recall": 0.0
    },
    {
      "symbol": "Q9Y253",
      "n_pred_pockets": 21,
      "used": "p_gbdt",
      "top20_hit": 0.333333,
      "center_hit_4A": {
        "n_ligand_centers": 4,
        "n_pred_topn": 3,
        "n_hit": 0,
        "radius_angstrom": 4.0,
        "top_n": 3,
        "hit_rate": 0.0
      },
      "n_experimental_residues": 24,
      "n_predicted_residues_topn": 8,
      "n_overlap": 2,
      "top_n": 3,
      "recall": 0.083333
    }
  ],
  "ligand_type_strata": {
    "ligand": {
      "n": 8374,
      "n_pos": 735,
      "n_neg": 7639,
      "auroc": 0.6994040606162611,
      "auprc": 0.1953968960265278
    },
    "cofactor": {
      "n": 8374,
      "n_pos": 95,
      "n_neg": 8279,
      "auroc": 0.6722423887960025,
      "auprc": 0.03409556425934747
    }
  },
  "per_gene_B2": [
    {
      "n": 253,
      "n_pos": 25,
      "n_neg": 228,
      "auroc": 0.8637719298245613,
      "auprc": 0.38716187274362224,
      "group": "O14965",
      "n_labelled": 253
    },
    {
      "n": 261,
      "n_pos": 21,
      "n_neg": 240,
      "auroc": 0.8238095238095239,
      "auprc": 0.3293353725121572,
      "group": "O43570",
      "n_labelled": 261
    },
    {
      "n": 291,
      "n_pos": 32,
      "n_neg": 259,
      "auroc": 0.5939309845559846,
      "auprc": 0.12606902227957692,
      "group": "O60674",
      "n_labelled": 291
    },
    {
      "n": 135,
      "n_pos": 18,
      "n_neg": 117,
      "auroc": 0.7412155745489079,
      "auprc": 0.34738104269653225,
      "group": "O95989",
      "n_labelled": 135
    },
    {
      "n": 257,
      "n_pos": 36,
      "n_neg": 221,
      "auroc": 0.830316742081448,
      "auprc": 0.5516709692811802,
      "group": "P00915",
      "n_labelled": 257
    },
    {
      "n": 256,
      "n_pos": 18,
      "n_neg": 238,
      "auroc": 0.8401027077497666,
      "auprc": 0.27690041104404656,
      "group": "P00918",
      "n_labelled": 256
    },
    {
      "n": 115,
      "n_pos": 13,
      "n_neg": 102,
      "auroc": 0.6527149321266968,
      "auprc": 0.24953614057103352,
      "group": "P02766",
      "n_labelled": 115
    },
    {
      "n": 312,
      "n_pos": 44,
      "n_neg": 268,
      "auroc": 0.7718792401628223,
      "auprc": 0.30985086841620546,
      "group": "P04629",
      "n_labelled": 312
    },
    {
      "n": 191,
      "n_pos": 21,
      "n_neg": 170,
      "auroc": 0.6366946778711484,
      "auprc": 0.18032834319250043,
      "group": "P06730",
      "n_labelled": 191
    },
    {
      "n": 285,
      "n_pos": 18,
      "n_neg": 267,
      "auroc": 0.7114024136496047,
      "auprc": 0.12663172305817885,
      "group": "P07550",
      "n_labelled": 285
    },
    {
      "n": 140,
      "n_pos": 26,
      "n_neg": 114,
      "auroc": 0.650472334682861,
      "auprc": 0.3915951434112811,
      "group": "P10415",
      "n_labelled": 140
    },
    {
      "n": 316,
      "n_pos": 45,
      "n_neg": 271,
      "auroc": 0.7941779417794177,
      "auprc": 0.5035815389334121,
      "group": "P15121",
      "n_labelled": 316
    },
    {
      "n": 291,
      "n_pos": 25,
      "n_neg": 266,
      "auroc": 0.46699248120300757,
      "auprc": 0.08518003192362963,
      "group": "P19793",
      "n_labelled": 291
    },
    {
      "n": 624,
      "n_pos": 40,
      "n_neg": 584,
      "auroc": 0.523972602739726,
      "auprc": 0.06299541909407311,
      "group": "P22102",
      "n_labelled": 624
    },
    {
      "n": 192,
      "n_pos": 16,
      "n_neg": 176,
      "auroc": 0.7956321022727273,
      "auprc": 0.2745799553980865,
      "group": "P28074",
      "n_labelled": 192
    },
    {
      "n": 164,
      "n_pos": 28,
      "n_neg": 136,
      "auroc": 0.4616596638655463,
      "auprc": 0.23123380350518574,
      "group": "P30405",
      "n_labelled": 164
    },
    {
      "n": 122,
      "n_pos": 52,
      "n_neg": 70,
      "auroc": 0.657554945054945,
      "auprc": 0.5709038877231658,
      "group": "P41182",
      "n_labelled": 122
    },
    {
      "n": 293,
      "n_pos": 28,
      "n_neg": 265,
      "auroc": 0.8760107816711591,
      "auprc": 0.5469677887768823,
      "group": "P48730",
      "n_labelled": 293
    },
    {
      "n": 333,
      "n_pos": 25,
      "n_neg": 308,
      "auroc": 0.9046103896103896,
      "auprc": 0.4603513408365075,
      "group": "P49759",
      "n_labelled": 333
    },
    {
      "n": 134,
      "n_pos": 30,
      "n_neg": 104,
      "auroc": 0.826923076923077,
      "auprc": 0.609201613773674,
      "group": "P50120",
      "n_labelled": 134
    },
    {
      "n": 231,
      "n_pos": 31,
      "n_neg": 200,
      "auroc": 0.6706451612903226,
      "auprc": 0.2094570561512643,
      "group": "P51449",
      "n_labelled": 231
    },
    {
      "n": 281,
      "n_pos": 24,
      "n_neg": 257,
      "auroc": 0.7949092088197147,
      "auprc": 0.2360572973424525,
      "group": "P52333",
      "n_labelled": 281
    },
    {
      "n": 301,
      "n_pos": 24,
      "n_neg": 277,
      "auroc": 0.6353038507821902,
      "auprc": 0.10978481649750148,
      "group": "P53355",
      "n_labelled": 301
    },
    {
      "n": 177,
      "n_pos": 20,
      "n_neg": 157,
      "auroc": 0.7885350318471338,
      "auprc": 0.4406350246734284,
      "group": "P63000",
      "n_labelled": 177
    },
    {
      "n": 173,
      "n_pos": 10,
      "n_neg": 163,
      "auroc": 0.2723926380368098,
      "auprc": 0.04113225831061991,
      "group": "Q07699",
      "n_labelled": 173
    },
    {
      "n": 281,
      "n_pos": 29,
      "n_neg": 252,
      "auroc": 0.6973180076628352,
      "auprc": 0.199501148422017,
      "group": "Q08345",
      "n_labelled": 281
    },
    {
      "n": 198,
      "n_pos": 21,
      "n_neg": 177,
      "auroc": 0.5028248587570621,
      "auprc": 0.10101427330293691,
      "group": "Q460N3",
      "n_labelled": 198
    },
    {
      "n": 301,
      "n_pos": 33,
      "n_neg": 268,
      "auroc": 0.8107756671189507,
      "auprc": 0.49133855512668395,
      "group": "Q8IXJ6",
      "n_labelled": 301
    },
    {
      "n": 460,
      "n_pos": 17,
      "n_neg": 443,
      "auroc": 0.3834816093480282,
      "auprc": 0.043319905756408844,
      "group": "Q92835",
      "n_labelled": 460
    },
    {
      "n": 198,
      "n_pos": 22,
      "n_neg": 176,
      "auroc": 0.8236053719008265,
      "auprc": 0.4649829817153516,
      "group": "Q99436",
      "n_labelled": 198
    },
    {
      "n": 379,
      "n_pos": 14,
      "n_neg": 365,
      "auroc": 0.8459882583170254,
      "auprc": 0.1401145640702447,
      "group": "Q9UNA4",
      "n_labelled": 379
    },
    {
      "n": 429,
      "n_pos": 24,
      "n_neg": 405,
      "auroc": 0.8943415637860082,
      "auprc": 0.33645145659246445,
      "group": "Q9Y253",
      "n_labelled": 429
    }
  ],
  "tool_coverage": {
    "n_test_with_fpocket": 0,
    "n_test_with_p2rank": 0,
    "n_test_genes": 32
  }
}

## Labels
Positives are the union of residues within 5 Å of a drug-like ligand or organic cofactor across multiple SIFTS-mapped PDBs for the same UniProt. Sugars, metals, and crystallisation artifacts are excluded.
{
  "schema": "druglike-v1",
  "feature_gate": {
    "n_train": 31486,
    "n_pos": 3597,
    "ligsite_z": 0.549152617440203,
    "pocketness_z": 0.5387372662943479,
    "sasa_z": 0.4458855483262199,
    "hemisphere_z": 0.5101800514177429,
    "cleft_z": 0.45413740696679183,
    "burial_z": 0.5658500362048274,
    "win_ligsite_z": 0.5664093347218555
  },
  "n_labelled_genes": 166,
  "n_pos_all": 4427,
  "n_pos_ligand": 3715,
  "n_pos_cofactor": 712,
  "n_pdb_used": 311
}

## Conservation
{
  "tool": "panel_cluster_nw",
  "available": true,
  "note": "MMseqs2/HMMER not on PATH. Conservation is Shannon occupancy from Needleman–Wunsch alignments of 4-mer cluster homologs in the training panel only.",
  "n_genes_with_homologs": 39
}

## External baselines
fpocket and P2Rank are tool outputs, never Landfall features. Comparison uses the same test proteins where residue sets exist. Residue-ranking AUROC for this GBDT is above P2Rank on the frozen 32; pocket localization is not. See `docs/l2-localization-stop.md`.

## Limits
GBDT residue ranking is the reported L2 task. Pocket finding was tried on train only (surface points, ligsite ranker) and stopped after a paired bootstrap vs P2Rank that did not favour Landfall. No `l2-small-0.6`, no ESM, no second look at the frozen test. Test metrics are from one cluster hold-out.

Research/teaching only.
