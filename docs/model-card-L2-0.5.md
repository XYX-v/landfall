# Model card L2 — ligand-binding residue prediction

- model_version: `l2-small-0.5`
- data_version: `dd481ef19733c449`
- git_commit: `None`
- config: `configs/l2_small.yaml`
- trained_at: 2026-11-20T08:08:55+00:00

## Task
On AlphaFold models (no ligand in the input), predict which UniProt residues contact a small molecule. Labels are experimental PDB drug-like / organic-cofactor atoms within 5 Å, SIFTS-mapped. Sugars, metals, and crystallisation artifacts are excluded.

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
    "P00749",
    "P00797",
    "P01850",
    "P01911",
    "P03372",
    "P04181",
    "P04746",
    "P05413",
    "P06239",
    "P06746",
    "P07711",
    "P08684",
    "P08709",
    "P09211",
    "P09467",
    "P0C024",
    "P0DP23",
    "P11086",
    "P11309",
    "P11473",
    "P12004",
    "P14174",
    "P14867",
    "P14902",
    "P15090",
    "P16083",
    "P16442",
    "P17612",
    "P17931",
    "P17980",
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
    "P28472",
    "P28482",
    "P28845",
    "P28907",
    "P29274",
    "P29373",
    "P30419",
    "P31153",
    "P31749",
    "P31947",
    "P33981",
    "P35372",
    "P35998",
    "P37231",
    "P37840",
    "P39900",
    "P40337",
    "P42330",
    "P43220",
    "P43235",
    "P43490",
    "P43686",
    "P45452",
    "P46781",
    "P49773",
    "P49841",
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
    "P62942",
    "P63096",
    "P68363",
    "P68400",
    "P68871",
    "P69905",
    "P98170",
    "Q00987",
    "Q02127",
    "Q02750",
    "Q03181",
    "Q04771",
    "Q06187",
    "Q06609",
    "Q07817",
    "Q07869",
    "Q12866",
    "Q13451",
    "Q13526",
    "Q15119",
    "Q15562",
    "Q16539",
    "Q6P988",
    "Q7RTV0",
    "Q7Z4V5",
    "Q8N6T7",
    "Q8N884",
    "Q92731",
    "Q92769",
    "Q92918",
    "Q95460",
    "Q96MU7",
    "Q96RI1",
    "Q96SW2",
    "Q9BY41",
    "Q9GZT9",
    "Q9H2K2",
    "Q9H7B4",
    "Q9H7Z6",
    "Q9H999",
    "Q9NP87",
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
    "P00374",
    "P00915",
    "P00918",
    "P02766",
    "P04629",
    "P06730",
    "P07550",
    "P10275",
    "P10415",
    "P11172",
    "P14324",
    "P15121",
    "P19793",
    "P22102",
    "P28074",
    "P29474",
    "P29475",
    "P30405",
    "P36639",
    "P41182",
    "P48730",
    "P49366",
    "P49759",
    "P50120",
    "P51398",
    "P51449",
    "P52333",
    "P53355",
    "P61586",
    "P62701",
    "P62937",
    "P63000",
    "Q07699",
    "Q07820",
    "Q08345",
    "Q13627",
    "Q460N3",
    "Q86WV6",
    "Q8IXJ6",
    "Q92835",
    "Q99436",
    "Q9NWZ3",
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
    "n": 12849,
    "n_pos": 1326,
    "n_neg": 11523,
    "auroc": 0.5161743206484926,
    "auprc": 0.11312622131493698,
    "auroc_ci": [
      0.49877558334449035,
      0.5332474543322049
    ],
    "auprc_ci": [
      0.10477896944445426,
      0.12264929027298294
    ],
    "n_boot": 200
  },
  "B0_cleft": {
    "n": 12849,
    "n_pos": 1326,
    "n_neg": 11523,
    "auroc": 0.467320163267144,
    "auprc": 0.09599137972859313,
    "auroc_ci": [
      0.4483526093435811,
      0.4828152228270369
    ],
    "auprc_ci": [
      0.09010357509822638,
      0.10347307855880503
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
    "n": 12849,
    "n_pos": 1326,
    "n_neg": 11523,
    "auroc": 0.6699594777262969,
    "auprc": 0.2171259163110868,
    "auroc_ci": [
      0.656020391805686,
      0.6872635210466495
    ],
    "auprc_ci": [
      0.1948913538046934,
      0.2392842696150777
    ],
    "n_boot": 200
  },
  "D_gnn": {
    "n": 12849,
    "n_pos": 1326,
    "n_neg": 11523,
    "auroc": 0.560405584005443,
    "auprc": 0.11702724427960134,
    "auroc_ci": [
      0.5459365420684305,
      0.5767434582646745
    ],
    "auprc_ci": [
      0.10841559591406304,
      0.12575437707031162
    ],
    "n_boot": 200
  },
  "B2_gbdt_no_evo": {
    "n": 12849,
    "n_pos": 1326,
    "n_neg": 11523,
    "auroc": 0.6803780137279379,
    "auprc": 0.22160777683617675
  },
  "B2_gbdt_ligand_only": {
    "n": 12849,
    "n_pos": 1155,
    "n_neg": 11694,
    "auroc": 0.6719087821704549,
    "auprc": 0.18540419566735705
  },
  "product_model": "B2_gbdt",
  "inner_val": "{\"hold_cluster\": \"c01\", \"ranked\": [[\"B2_gbdt\", 0.22173129126989882], [\"D_gnn\", 0.1806725394745638], [\"B0_pocketness\", 0.11180987557766855], [\"B0_cleft\", 0.06382830426955118]]}",
  "pocket_recall": [
    {
      "symbol": "O14965",
      "n_pred_pockets": 10,
      "used": "p_gbdt",
      "top20_hit": 0.4,
      "center_hit_4A": {
        "n_ligand_centers": 2,
        "n_pred_topn": 3,
        "n_hit": 2,
        "radius_angstrom": 4.0,
        "top_n": 3,
        "hit_rate": 1.0
      },
      "n_experimental_residues": 25,
      "n_predicted_residues_topn": 11,
      "n_overlap": 8,
      "top_n": 3,
      "recall": 0.32
    },
    {
      "symbol": "O43570",
      "n_pred_pockets": 12,
      "used": "p_gbdt",
      "top20_hit": 0.47619,
      "center_hit_4A": {
        "n_ligand_centers": 4,
        "n_pred_topn": 3,
        "n_hit": 0,
        "radius_angstrom": 4.0,
        "top_n": 3,
        "hit_rate": 0.0
      },
      "n_experimental_residues": 21,
      "n_predicted_residues_topn": 6,
      "n_overlap": 3,
      "top_n": 3,
      "recall": 0.142857
    },
    {
      "symbol": "O60674",
      "n_pred_pockets": 9,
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
      "n_predicted_residues_topn": 7,
      "n_overlap": 0,
      "top_n": 3,
      "recall": 0.0
    },
    {
      "symbol": "O95989",
      "n_pred_pockets": 7,
      "used": "p_gbdt",
      "top20_hit": 0.5,
      "center_hit_4A": {
        "n_ligand_centers": 2,
        "n_pred_topn": 3,
        "n_hit": 0,
        "radius_angstrom": 4.0,
        "top_n": 3,
        "hit_rate": 0.0
      },
      "n_experimental_residues": 18,
      "n_predicted_residues_topn": 31,
      "n_overlap": 5,
      "top_n": 3,
      "recall": 0.277778
    },
    {
      "symbol": "P00374",
      "n_pred_pockets": 13,
      "used": "p_gbdt",
      "top20_hit": 0.315789,
      "center_hit_4A": {
        "n_ligand_centers": 2,
        "n_pred_topn": 3,
        "n_hit": 2,
        "radius_angstrom": 4.0,
        "top_n": 3,
        "hit_rate": 1.0
      },
      "n_experimental_residues": 19,
      "n_predicted_residues_topn": 29,
      "n_overlap": 4,
      "top_n": 3,
      "recall": 0.210526
    },
    {
      "symbol": "P00915",
      "n_pred_pockets": 9,
      "used": "p_gbdt",
      "top20_hit": 0.416667,
      "center_hit_4A": {
        "n_ligand_centers": 8,
        "n_pred_topn": 3,
        "n_hit": 0,
        "radius_angstrom": 4.0,
        "top_n": 3,
        "hit_rate": 0.0
      },
      "n_experimental_residues": 36,
      "n_predicted_residues_topn": 34,
      "n_overlap": 0,
      "top_n": 3,
      "recall": 0.0
    },
    {
      "symbol": "P00918",
      "n_pred_pockets": 12,
      "used": "p_gbdt",
      "top20_hit": 0.5,
      "center_hit_4A": {
        "n_ligand_centers": 2,
        "n_pred_topn": 3,
        "n_hit": 0,
        "radius_angstrom": 4.0,
        "top_n": 3,
        "hit_rate": 0.0
      },
      "n_experimental_residues": 18,
      "n_predicted_residues_topn": 21,
      "n_overlap": 3,
      "top_n": 3,
      "recall": 0.166667
    },
    {
      "symbol": "P02766",
      "n_pred_pockets": 5,
      "used": "p_gbdt",
      "top20_hit": 0.461538,
      "center_hit_4A": {
        "n_ligand_centers": 4,
        "n_pred_topn": 3,
        "n_hit": 0,
        "radius_angstrom": 4.0,
        "top_n": 3,
        "hit_rate": 0.0
      },
      "n_experimental_residues": 13,
      "n_predicted_residues_topn": 23,
      "n_overlap": 3,
      "top_n": 3,
      "recall": 0.230769
    },
    {
      "symbol": "P04629",
      "n_pred_pockets": 14,
      "used": "p_gbdt",
      "top20_hit": 0.136364,
      "center_hit_4A": {
        "n_ligand_centers": 4,
        "n_pred_topn": 3,
        "n_hit": 0,
        "radius_angstrom": 4.0,
        "top_n": 3,
        "hit_rate": 0.0
      },
      "n_experimental_residues": 44,
      "n_predicted_residues_topn": 8,
      "n_overlap": 0,
      "top_n": 3,
      "recall": 0.0
    },
    {
      "symbol": "P06730",
      "n_pred_pockets": 11,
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
      "n_experimental_residues": 21,
      "n_predicted_residues_topn": 23,
      "n_overlap": 6,
      "top_n": 3,
      "recall": 0.285714
    },
    {
      "symbol": "P07550",
      "n_pred_pockets": 14,
      "used": "p_gbdt",
      "top20_hit": 0.111111,
      "center_hit_4A": {
        "n_ligand_centers": 3,
        "n_pred_topn": 3,
        "n_hit": 2,
        "radius_angstrom": 4.0,
        "top_n": 3,
        "hit_rate": 0.666667
      },
      "n_experimental_residues": 18,
      "n_predicted_residues_topn": 6,
      "n_overlap": 3,
      "top_n": 3,
      "recall": 0.166667
    },
    {
      "symbol": "P10275",
      "n_pred_pockets": 14,
      "used": "p_gbdt",
      "top20_hit": 0.045455,
      "center_hit_4A": {
        "n_ligand_centers": 2,
        "n_pred_topn": 3,
        "n_hit": 0,
        "radius_angstrom": 4.0,
        "top_n": 3,
        "hit_rate": 0.0
      },
      "n_experimental_residues": 22,
      "n_predicted_residues_topn": 12,
      "n_overlap": 2,
      "top_n": 3,
      "recall": 0.090909
    },
    {
      "symbol": "P10415",
      "n_pred_pockets": 7,
      "used": "p_gbdt",
      "top20_hit": 0.346154,
      "center_hit_4A": {
        "n_ligand_centers": 4,
        "n_pred_topn": 3,
        "n_hit": 0,
        "radius_angstrom": 4.0,
        "top_n": 3,
        "hit_rate": 0.0
      },
      "n_experimental_residues": 26,
      "n_predicted_residues_topn": 34,
      "n_overlap": 6,
      "top_n": 3,
      "recall": 0.230769
    },
    {
      "symbol": "P11172",
      "n_pred_pockets": 13,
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
      "n_predicted_residues_topn": 34,
      "n_overlap": 7,
      "top_n": 3,
      "recall": 0.291667
    },
    {
      "symbol": "P14324",
      "n_pred_pockets": 12,
      "used": "p_gbdt",
      "top20_hit": 0.25,
      "center_hit_4A": {
        "n_ligand_centers": 2,
        "n_pred_topn": 3,
        "n_hit": 0,
        "radius_angstrom": 4.0,
        "top_n": 3,
        "hit_rate": 0.0
      },
      "n_experimental_residues": 36,
      "n_predicted_residues_topn": 31,
      "n_overlap": 0,
      "top_n": 3,
      "recall": 0.0
    },
    {
      "symbol": "P15121",
      "n_pred_pockets": 13,
      "used": "p_gbdt",
      "top20_hit": 0.311111,
      "center_hit_4A": {
        "n_ligand_centers": 4,
        "n_pred_topn": 3,
        "n_hit": 0,
        "radius_angstrom": 4.0,
        "top_n": 3,
        "hit_rate": 0.0
      },
      "n_experimental_residues": 45,
      "n_predicted_residues_topn": 33,
      "n_overlap": 3,
      "top_n": 3,
      "recall": 0.066667
    },
    {
      "symbol": "P19793",
      "n_pred_pockets": 11,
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
      "n_experimental_residues": 25,
      "n_predicted_residues_topn": 21,
      "n_overlap": 0,
      "top_n": 3,
      "recall": 0.0
    },
    {
      "symbol": "P22102",
      "n_pred_pockets": 30,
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
      "n_predicted_residues_topn": 10,
      "n_overlap": 0,
      "top_n": 3,
      "recall": 0.0
    },
    {
      "symbol": "P28074",
      "n_pred_pockets": 8,
      "used": "p_gbdt",
      "top20_hit": 0.375,
      "center_hit_4A": {
        "n_ligand_centers": 6,
        "n_pred_topn": 3,
        "n_hit": 0,
        "radius_angstrom": 4.0,
        "top_n": 3,
        "hit_rate": 0.0
      },
      "n_experimental_residues": 16,
      "n_predicted_residues_topn": 31,
      "n_overlap": 13,
      "top_n": 3,
      "recall": 0.8125
    },
    {
      "symbol": "P29474",
      "n_pred_pockets": 19,
      "used": "p_gbdt",
      "top20_hit": 0.039474,
      "center_hit_4A": {
        "n_ligand_centers": 27,
        "n_pred_topn": 3,
        "n_hit": 0,
        "radius_angstrom": 4.0,
        "top_n": 3,
        "hit_rate": 0.0
      },
      "n_experimental_residues": 76,
      "n_predicted_residues_topn": 9,
      "n_overlap": 0,
      "top_n": 3,
      "recall": 0.0
    },
    {
      "symbol": "P29475",
      "n_pred_pockets": 21,
      "used": "p_gbdt",
      "top20_hit": 0.090909,
      "center_hit_4A": {
        "n_ligand_centers": 12,
        "n_pred_topn": 3,
        "n_hit": 0,
        "radius_angstrom": 4.0,
        "top_n": 3,
        "hit_rate": 0.0
      },
      "n_experimental_residues": 44,
      "n_predicted_residues_topn": 11,
      "n_overlap": 0,
      "top_n": 3,
      "recall": 0.0
    },
    {
      "symbol": "P30405",
      "n_pred_pockets": 11,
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
      "n_predicted_residues_topn": 24,
      "n_overlap": 1,
      "top_n": 3,
      "recall": 0.035714
    },
    {
      "symbol": "P36639",
      "n_pred_pockets": 8,
      "used": "p_gbdt",
      "top20_hit": 0.37037,
      "center_hit_4A": {
        "n_ligand_centers": 2,
        "n_pred_topn": 3,
        "n_hit": 0,
        "radius_angstrom": 4.0,
        "top_n": 3,
        "hit_rate": 0.0
      },
      "n_experimental_residues": 27,
      "n_predicted_residues_topn": 29,
      "n_overlap": 5,
      "top_n": 3,
      "recall": 0.185185
    },
    {
      "symbol": "P41182",
      "n_pred_pockets": 10,
      "used": "p_gbdt",
      "top20_hit": 0.230769,
      "center_hit_4A": {
        "n_ligand_centers": 13,
        "n_pred_topn": 3,
        "n_hit": 0,
        "radius_angstrom": 4.0,
        "top_n": 3,
        "hit_rate": 0.0
      },
      "n_experimental_residues": 52,
      "n_predicted_residues_topn": 9,
      "n_overlap": 1,
      "top_n": 3,
      "recall": 0.019231
    },
    {
      "symbol": "P48730",
      "n_pred_pockets": 13,
      "used": "p_gbdt",
      "top20_hit": 0.464286,
      "center_hit_4A": {
        "n_ligand_centers": 6,
        "n_pred_topn": 3,
        "n_hit": 0,
        "radius_angstrom": 4.0,
        "top_n": 3,
        "hit_rate": 0.0
      },
      "n_experimental_residues": 28,
      "n_predicted_residues_topn": 10,
      "n_overlap": 2,
      "top_n": 3,
      "recall": 0.071429
    },
    {
      "symbol": "P49366",
      "n_pred_pockets": 15,
      "used": "p_gbdt",
      "top20_hit": 0.2,
      "center_hit_4A": {
        "n_ligand_centers": 5,
        "n_pred_topn": 3,
        "n_hit": 0,
        "radius_angstrom": 4.0,
        "top_n": 3,
        "hit_rate": 0.0
      },
      "n_experimental_residues": 40,
      "n_predicted_residues_topn": 12,
      "n_overlap": 0,
      "top_n": 3,
      "recall": 0.0
    },
    {
      "symbol": "P49759",
      "n_pred_pockets": 14,
      "used": "p_gbdt",
      "top20_hit": 0.28,
      "center_hit_4A": {
        "n_ligand_centers": 4,
        "n_pred_topn": 3,
        "n_hit": 0,
        "radius_angstrom": 4.0,
        "top_n": 3,
        "hit_rate": 0.0
      },
      "n_experimental_residues": 25,
      "n_predicted_residues_topn": 11,
      "n_overlap": 0,
      "top_n": 3,
      "recall": 0.0
    },
    {
      "symbol": "P50120",
      "n_pred_pockets": 6,
      "used": "p_gbdt",
      "top20_hit": 0.366667,
      "center_hit_4A": {
        "n_ligand_centers": 4,
        "n_pred_topn": 3,
        "n_hit": 0,
        "radius_angstrom": 4.0,
        "top_n": 3,
        "hit_rate": 0.0
      },
      "n_experimental_residues": 30,
      "n_predicted_residues_topn": 23,
      "n_overlap": 6,
      "top_n": 3,
      "recall": 0.2
    },
    {
      "symbol": "P51398",
      "n_pred_pockets": 9,
      "used": "p_gbdt",
      "top20_hit": 0.219512,
      "center_hit_4A": {
        "n_ligand_centers": 12,
        "n_pred_topn": 3,
        "n_hit": 2,
        "radius_angstrom": 4.0,
        "top_n": 3,
        "hit_rate": 0.166667
      },
      "n_experimental_residues": 41,
      "n_predicted_residues_topn": 14,
      "n_overlap": 7,
      "top_n": 3,
      "recall": 0.170732
    },
    {
      "symbol": "P51449",
      "n_pred_pockets": 10,
      "used": "p_gbdt",
      "top20_hit": 0.225806,
      "center_hit_4A": {
        "n_ligand_centers": 3,
        "n_pred_topn": 3,
        "n_hit": 1,
        "radius_angstrom": 4.0,
        "top_n": 3,
        "hit_rate": 0.333333
      },
      "n_experimental_residues": 31,
      "n_predicted_residues_topn": 11,
      "n_overlap": 6,
      "top_n": 3,
      "recall": 0.193548
    },
    {
      "symbol": "P52333",
      "n_pred_pockets": 12,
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
      "n_predicted_residues_topn": 18,
      "n_overlap": 0,
      "top_n": 3,
      "recall": 0.0
    },
    {
      "symbol": "P53355",
      "n_pred_pockets": 13,
      "used": "p_gbdt",
      "top20_hit": 0.041667,
      "center_hit_4A": {
        "n_ligand_centers": 2,
        "n_pred_topn": 3,
        "n_hit": 0,
        "radius_angstrom": 4.0,
        "top_n": 3,
        "hit_rate": 0.0
      },
      "n_experimental_residues": 24,
      "n_predicted_residues_topn": 14,
      "n_overlap": 0,
      "top_n": 3,
      "recall": 0.0
    },
    {
      "symbol": "P61586",
      "n_pred_pockets": 10,
      "used": "p_gbdt",
      "top20_hit": 0.3,
      "center_hit_4A": {
        "n_ligand_centers": 2,
        "n_pred_topn": 3,
        "n_hit": 0,
        "radius_angstrom": 4.0,
        "top_n": 3,
        "hit_rate": 0.0
      },
      "n_experimental_residues": 20,
      "n_predicted_residues_topn": 31,
      "n_overlap": 4,
      "top_n": 3,
      "recall": 0.2
    },
    {
      "symbol": "P62701",
      "n_pred_pockets": 15,
      "used": "p_gbdt",
      "top20_hit": 0.090909,
      "center_hit_4A": {
        "n_ligand_centers": 8,
        "n_pred_topn": 3,
        "n_hit": 0,
        "radius_angstrom": 4.0,
        "top_n": 3,
        "hit_rate": 0.0
      },
      "n_experimental_residues": 11,
      "n_predicted_residues_topn": 27,
      "n_overlap": 4,
      "top_n": 3,
      "recall": 0.363636
    },
    {
      "symbol": "P62937",
      "n_pred_pockets": 8,
      "used": "p_gbdt",
      "top20_hit": 0.259259,
      "center_hit_4A": {
        "n_ligand_centers": 4,
        "n_pred_topn": 3,
        "n_hit": 0,
        "radius_angstrom": 4.0,
        "top_n": 3,
        "hit_rate": 0.0
      },
      "n_experimental_residues": 27,
      "n_predicted_residues_topn": 15,
      "n_overlap": 2,
      "top_n": 3,
      "recall": 0.074074
    },
    {
      "symbol": "P63000",
      "n_pred_pockets": 9,
      "used": "p_gbdt",
      "top20_hit": 0.55,
      "center_hit_4A": {
        "n_ligand_centers": 2,
        "n_pred_topn": 3,
        "n_hit": 0,
        "radius_angstrom": 4.0,
        "top_n": 3,
        "hit_rate": 0.0
      },
      "n_experimental_residues": 20,
      "n_predicted_residues_topn": 34,
      "n_overlap": 0,
      "top_n": 3,
      "recall": 0.0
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
      "n_predicted_residues_topn": 13,
      "n_overlap": 0,
      "top_n": 3,
      "recall": 0.0
    },
    {
      "symbol": "Q07820",
      "n_pred_pockets": 7,
      "used": "p_gbdt",
      "top20_hit": 0.533333,
      "center_hit_4A": {
        "n_ligand_centers": 2,
        "n_pred_topn": 3,
        "n_hit": 0,
        "radius_angstrom": 4.0,
        "top_n": 3,
        "hit_rate": 0.0
      },
      "n_experimental_residues": 15,
      "n_predicted_residues_topn": 13,
      "n_overlap": 4,
      "top_n": 3,
      "recall": 0.266667
    },
    {
      "symbol": "Q08345",
      "n_pred_pockets": 17,
      "used": "p_gbdt",
      "top20_hit": 0.206897,
      "center_hit_4A": {
        "n_ligand_centers": 2,
        "n_pred_topn": 3,
        "n_hit": 0,
        "radius_angstrom": 4.0,
        "top_n": 3,
        "hit_rate": 0.0
      },
      "n_experimental_residues": 29,
      "n_predicted_residues_topn": 15,
      "n_overlap": 0,
      "top_n": 3,
      "recall": 0.0
    },
    {
      "symbol": "Q13627",
      "n_pred_pockets": 19,
      "used": "p_gbdt",
      "top20_hit": 0.193548,
      "center_hit_4A": {
        "n_ligand_centers": 16,
        "n_pred_topn": 3,
        "n_hit": 0,
        "radius_angstrom": 4.0,
        "top_n": 3,
        "hit_rate": 0.0
      },
      "n_experimental_residues": 31,
      "n_predicted_residues_topn": 15,
      "n_overlap": 3,
      "top_n": 3,
      "recall": 0.096774
    },
    {
      "symbol": "Q460N3",
      "n_pred_pockets": 7,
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
      "n_predicted_residues_topn": 13,
      "n_overlap": 4,
      "top_n": 3,
      "recall": 0.190476
    },
    {
      "symbol": "Q86WV6",
      "n_pred_pockets": 17,
      "used": "p_gbdt",
      "top20_hit": 0.03125,
      "center_hit_4A": {
        "n_ligand_centers": 5,
        "n_pred_topn": 3,
        "n_hit": 0,
        "radius_angstrom": 4.0,
        "top_n": 3,
        "hit_rate": 0.0
      },
      "n_experimental_residues": 32,
      "n_predicted_residues_topn": 13,
      "n_overlap": 4,
      "top_n": 3,
      "recall": 0.125
    },
    {
      "symbol": "Q8IXJ6",
      "n_pred_pockets": 10,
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
      "n_predicted_residues_topn": 17,
      "n_overlap": 4,
      "top_n": 3,
      "recall": 0.121212
    },
    {
      "symbol": "Q92835",
      "n_pred_pockets": 24,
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
      "n_predicted_residues_topn": 13,
      "n_overlap": 0,
      "top_n": 3,
      "recall": 0.0
    },
    {
      "symbol": "Q99436",
      "n_pred_pockets": 10,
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
      "n_experimental_residues": 22,
      "n_predicted_residues_topn": 31,
      "n_overlap": 1,
      "top_n": 3,
      "recall": 0.045455
    },
    {
      "symbol": "Q9NWZ3",
      "n_pred_pockets": 10,
      "used": "p_gbdt",
      "top20_hit": 0.096774,
      "center_hit_4A": {
        "n_ligand_centers": 4,
        "n_pred_topn": 3,
        "n_hit": 0,
        "radius_angstrom": 4.0,
        "top_n": 3,
        "hit_rate": 0.0
      },
      "n_experimental_residues": 31,
      "n_predicted_residues_topn": 16,
      "n_overlap": 3,
      "top_n": 3,
      "recall": 0.096774
    },
    {
      "symbol": "Q9UNA4",
      "n_pred_pockets": 17,
      "used": "p_gbdt",
      "top20_hit": 0.214286,
      "center_hit_4A": {
        "n_ligand_centers": 2,
        "n_pred_topn": 3,
        "n_hit": 0,
        "radius_angstrom": 4.0,
        "top_n": 3,
        "hit_rate": 0.0
      },
      "n_experimental_residues": 14,
      "n_predicted_residues_topn": 17,
      "n_overlap": 0,
      "top_n": 3,
      "recall": 0.0
    },
    {
      "symbol": "Q9Y253",
      "n_pred_pockets": 18,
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
      "n_predicted_residues_topn": 11,
      "n_overlap": 0,
      "top_n": 3,
      "recall": 0.0
    }
  ],
  "ligand_type_strata": {
    "ligand": {
      "n": 12849,
      "n_pos": 1155,
      "n_neg": 11694,
      "auroc": 0.6612382344296147,
      "auprc": 0.1876828283168638
    },
    "cofactor": {
      "n": 12849,
      "n_pos": 171,
      "n_neg": 12678,
      "auroc": 0.6933265619219737,
      "auprc": 0.031007106926463447
    }
  },
  "per_gene_B2": [
    {
      "n": 253,
      "n_pos": 25,
      "n_neg": 228,
      "auroc": 0.8610526315789475,
      "auprc": 0.37851371178529,
      "group": "O14965",
      "n_labelled": 253
    },
    {
      "n": 261,
      "n_pos": 21,
      "n_neg": 240,
      "auroc": 0.8551587301587301,
      "auprc": 0.4683665920916113,
      "group": "O43570",
      "n_labelled": 261
    },
    {
      "n": 291,
      "n_pos": 32,
      "n_neg": 259,
      "auroc": 0.6399613899613898,
      "auprc": 0.1449748911291633,
      "group": "O60674",
      "n_labelled": 291
    },
    {
      "n": 135,
      "n_pos": 18,
      "n_neg": 117,
      "auroc": 0.7359924026590693,
      "auprc": 0.35265604330936795,
      "group": "O95989",
      "n_labelled": 135
    },
    {
      "n": 186,
      "n_pos": 19,
      "n_neg": 167,
      "auroc": 0.762054837693035,
      "auprc": 0.28235403213599836,
      "group": "P00374",
      "n_labelled": 186
    },
    {
      "n": 257,
      "n_pos": 36,
      "n_neg": 221,
      "auroc": 0.7790346907993967,
      "auprc": 0.5655295915111438,
      "group": "P00915",
      "n_labelled": 257
    },
    {
      "n": 256,
      "n_pos": 18,
      "n_neg": 238,
      "auroc": 0.8485060690943045,
      "auprc": 0.4077045903623813,
      "group": "P00918",
      "n_labelled": 256
    },
    {
      "n": 115,
      "n_pos": 13,
      "n_neg": 102,
      "auroc": 0.6862745098039216,
      "auprc": 0.2869541281499707,
      "group": "P02766",
      "n_labelled": 115
    },
    {
      "n": 312,
      "n_pos": 44,
      "n_neg": 268,
      "auroc": 0.7867198100407056,
      "auprc": 0.3190089207377607,
      "group": "P04629",
      "n_labelled": 312
    },
    {
      "n": 191,
      "n_pos": 21,
      "n_neg": 170,
      "auroc": 0.534733893557423,
      "auprc": 0.24813221268330282,
      "group": "P06730",
      "n_labelled": 191
    },
    {
      "n": 285,
      "n_pos": 18,
      "n_neg": 267,
      "auroc": 0.7340823970037453,
      "auprc": 0.14069214035920038,
      "group": "P07550",
      "n_labelled": 285
    },
    {
      "n": 241,
      "n_pos": 22,
      "n_neg": 219,
      "auroc": 0.6459111664591117,
      "auprc": 0.160928779756224,
      "group": "P10275",
      "n_labelled": 241
    },
    {
      "n": 140,
      "n_pos": 26,
      "n_neg": 114,
      "auroc": 0.6946693657219973,
      "auprc": 0.4796145442425227,
      "group": "P10415",
      "n_labelled": 140
    },
    {
      "n": 257,
      "n_pos": 24,
      "n_neg": 233,
      "auroc": 0.7755722460658083,
      "auprc": 0.2514677447510637,
      "group": "P11172",
      "n_labelled": 257
    },
    {
      "n": 409,
      "n_pos": 36,
      "n_neg": 373,
      "auroc": 0.7025618111408997,
      "auprc": 0.30670658615700136,
      "group": "P14324",
      "n_labelled": 409
    },
    {
      "n": 316,
      "n_pos": 45,
      "n_neg": 271,
      "auroc": 0.8003280032800328,
      "auprc": 0.5042549047899421,
      "group": "P15121",
      "n_labelled": 316
    },
    {
      "n": 291,
      "n_pos": 25,
      "n_neg": 266,
      "auroc": 0.48593984962406017,
      "auprc": 0.08572657199588829,
      "group": "P19793",
      "n_labelled": 291
    },
    {
      "n": 624,
      "n_pos": 40,
      "n_neg": 584,
      "auroc": 0.5992294520547945,
      "auprc": 0.07422541691832332,
      "group": "P22102",
      "n_labelled": 624
    },
    {
      "n": 192,
      "n_pos": 16,
      "n_neg": 176,
      "auroc": 0.8522727272727273,
      "auprc": 0.31667363563439144,
      "group": "P28074",
      "n_labelled": 192
    },
    {
      "n": 402,
      "n_pos": 76,
      "n_neg": 326,
      "auroc": 0.4696076848563125,
      "auprc": 0.196866169779986,
      "group": "P29474",
      "n_labelled": 402
    },
    {
      "n": 414,
      "n_pos": 44,
      "n_neg": 370,
      "auroc": 0.6364864864864865,
      "auprc": 0.1618133201214742,
      "group": "P29475",
      "n_labelled": 414
    },
    {
      "n": 164,
      "n_pos": 28,
      "n_neg": 136,
      "auroc": 0.5186449579831932,
      "auprc": 0.2544990659367437,
      "group": "P30405",
      "n_labelled": 164
    },
    {
      "n": 155,
      "n_pos": 27,
      "n_neg": 128,
      "auroc": 0.7505787037037037,
      "auprc": 0.48519402494107594,
      "group": "P36639",
      "n_labelled": 155
    },
    {
      "n": 122,
      "n_pos": 52,
      "n_neg": 70,
      "auroc": 0.5972527472527472,
      "auprc": 0.5157086296812294,
      "group": "P41182",
      "n_labelled": 122
    },
    {
      "n": 293,
      "n_pos": 28,
      "n_neg": 265,
      "auroc": 0.8681940700808625,
      "auprc": 0.588040498582412,
      "group": "P48730",
      "n_labelled": 293
    },
    {
      "n": 361,
      "n_pos": 40,
      "n_neg": 321,
      "auroc": 0.650233644859813,
      "auprc": 0.23347024664673224,
      "group": "P49366",
      "n_labelled": 361
    },
    {
      "n": 333,
      "n_pos": 25,
      "n_neg": 308,
      "auroc": 0.8263636363636364,
      "auprc": 0.30448000415065013,
      "group": "P49759",
      "n_labelled": 333
    },
    {
      "n": 134,
      "n_pos": 30,
      "n_neg": 104,
      "auroc": 0.8192307692307692,
      "auprc": 0.5690520069294353,
      "group": "P50120",
      "n_labelled": 134
    },
    {
      "n": 352,
      "n_pos": 41,
      "n_neg": 311,
      "auroc": 0.6645753274252999,
      "auprc": 0.3076458661358548,
      "group": "P51398",
      "n_labelled": 352
    },
    {
      "n": 231,
      "n_pos": 31,
      "n_neg": 200,
      "auroc": 0.7182258064516129,
      "auprc": 0.34060747545482956,
      "group": "P51449",
      "n_labelled": 231
    },
    {
      "n": 281,
      "n_pos": 24,
      "n_neg": 257,
      "auroc": 0.8046368352788587,
      "auprc": 0.22452613147893638,
      "group": "P52333",
      "n_labelled": 281
    },
    {
      "n": 301,
      "n_pos": 24,
      "n_neg": 277,
      "auroc": 0.6886281588447654,
      "auprc": 0.13057613762929698,
      "group": "P53355",
      "n_labelled": 301
    },
    {
      "n": 179,
      "n_pos": 20,
      "n_neg": 159,
      "auroc": 0.7176100628930817,
      "auprc": 0.3218371765007415,
      "group": "P61586",
      "n_labelled": 179
    },
    {
      "n": 256,
      "n_pos": 11,
      "n_neg": 245,
      "auroc": 0.49907235621521334,
      "auprc": 0.048289505002165285,
      "group": "P62701",
      "n_labelled": 256
    },
    {
      "n": 165,
      "n_pos": 27,
      "n_neg": 138,
      "auroc": 0.5807836822329576,
      "auprc": 0.35529744602108754,
      "group": "P62937",
      "n_labelled": 165
    },
    {
      "n": 177,
      "n_pos": 20,
      "n_neg": 157,
      "auroc": 0.8124203821656051,
      "auprc": 0.4790508896018113,
      "group": "P63000",
      "n_labelled": 177
    },
    {
      "n": 173,
      "n_pos": 10,
      "n_neg": 163,
      "auroc": 0.241717791411043,
      "auprc": 0.0397636281759502,
      "group": "Q07699",
      "n_labelled": 173
    },
    {
      "n": 152,
      "n_pos": 15,
      "n_neg": 137,
      "auroc": 0.8180048661800486,
      "auprc": 0.33380215230670907,
      "group": "Q07820",
      "n_labelled": 152
    },
    {
      "n": 281,
      "n_pos": 29,
      "n_neg": 252,
      "auroc": 0.7895457033388068,
      "auprc": 0.2566352424616724,
      "group": "Q08345",
      "n_labelled": 281
    },
    {
      "n": 344,
      "n_pos": 31,
      "n_neg": 313,
      "auroc": 0.6802019993816345,
      "auprc": 0.3452427066819517,
      "group": "Q13627",
      "n_labelled": 344
    },
    {
      "n": 198,
      "n_pos": 21,
      "n_neg": 177,
      "auroc": 0.5232714554748453,
      "auprc": 0.1050910658996978,
      "group": "Q460N3",
      "n_labelled": 198
    },
    {
      "n": 326,
      "n_pos": 32,
      "n_neg": 294,
      "auroc": 0.4998937074829932,
      "auprc": 0.10243932926292659,
      "group": "Q86WV6",
      "n_labelled": 326
    },
    {
      "n": 301,
      "n_pos": 33,
      "n_neg": 268,
      "auroc": 0.7957937584803256,
      "auprc": 0.4583082653209273,
      "group": "Q8IXJ6",
      "n_labelled": 301
    },
    {
      "n": 460,
      "n_pos": 17,
      "n_neg": 443,
      "auroc": 0.495684504049927,
      "auprc": 0.038978393274476275,
      "group": "Q92835",
      "n_labelled": 460
    },
    {
      "n": 198,
      "n_pos": 22,
      "n_neg": 176,
      "auroc": 0.8254132231404959,
      "auprc": 0.49586119672141626,
      "group": "Q99436",
      "n_labelled": 198
    },
    {
      "n": 276,
      "n_pos": 31,
      "n_neg": 245,
      "auroc": 0.638973008558262,
      "auprc": 0.16520329802289777,
      "group": "Q9NWZ3",
      "n_labelled": 276
    },
    {
      "n": 379,
      "n_pos": 14,
      "n_neg": 365,
      "auroc": 0.8203522504892368,
      "auprc": 0.12784211276041207,
      "group": "Q9UNA4",
      "n_labelled": 379
    },
    {
      "n": 429,
      "n_pos": 24,
      "n_neg": 405,
      "auroc": 0.8650205761316873,
      "auprc": 0.26794327296758863,
      "group": "Q9Y253",
      "n_labelled": 429
    }
  ],
  "tool_coverage": {
    "n_test_with_fpocket": 0,
    "n_test_with_p2rank": 0,
    "n_test_genes": 48
  }
}

## Labels
Positives are the union of residues within 5 Å of a drug-like ligand or organic cofactor across multiple SIFTS-mapped PDBs for the same UniProt. Sugars, metals, and crystallisation artifacts are excluded.
{
  "schema": "druglike-v1",
  "feature_gate": {
    "n_train": 38167,
    "n_pos": 4295,
    "ligsite_z": 0.5478489037411542,
    "pocketness_z": 0.5370975707766222,
    "sasa_z": 0.44284009292258525,
    "hemisphere_z": 0.5018864589445275,
    "cleft_z": 0.4524130012433304,
    "burial_z": 0.5662247876412632,
    "win_ligsite_z": 0.5673110004492706
  },
  "n_labelled_genes": 218,
  "n_pos_all": 5621,
  "n_pos_ligand": 4959,
  "n_pos_cofactor": 662,
  "n_pdb_used": 408
}

## Conservation
{
  "tool": "panel_cluster_nw",
  "available": true,
  "note": "MMseqs2/HMMER not on PATH. Conservation is Shannon occupancy from Needleman–Wunsch alignments of 4-mer cluster homologs in the training panel only.",
  "n_genes_with_homologs": 39
}

## External baselines
fpocket and P2Rank are tool outputs, never Landfall features. Comparison uses the same test proteins where residue sets exist. This 0.5 run is residue scoring on the frozen 0.4 test proteins only. Pocket localization stop: `docs/l2-localization-stop.md`.

## Limits
Neighborhood features are for this 0.5 checkpoint. They must not be fed to the frozen 0.4 GBDT. Pocket finding is out of scope for 0.5. No `l2-small-0.6`. Test metrics on the frozen 32 were scored once.

Research/teaching only.
