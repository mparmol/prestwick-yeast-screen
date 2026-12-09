"""Verify reference metadata against Crossref (PLOS ONE revision).
Old references: looked up by DOI. New candidate references: bibliographic search."""
import json, sys, time, urllib.request, urllib.parse

OLD = {
 1: "10.1038/nrd.2018.168", 2: "10.1534/genetics.111.130765", 3: "10.1038/nrd.2017.111",
 4: "10.1038/nrd3480", 5: "10.1534/genetics.114.161620", 6: "10.1126/science.1150021",
 7: "10.1038/nbt919", 8: "10.1093/molbev/mst187", 9: "10.21105/joss.04523",
 10: "10.1128/aem.56.6.1875-1881.1990", 11: "10.1177/108705719900400206", 12: "10.1038/nbt1186",
 13: "10.1177/1087057103258285", 14: "10.1038/nmeth.1351", 15: "10.1177/1087057103256465",
 16: "10.1038/sj.bjp.0707373", 17: "10.1016/j.ygeno.2006.12.014", 18: "10.1177/1087057105285610",
 21: "10.18637/jss.v031.i07", 22: "10.32614/RJ-2019-023", 25: "10.1007/s11222-014-9485-x",
 26: "10.1186/s12859-016-1016-7", 27: "10.18637/jss.v080.i01", 28: "10.18637/jss.v076.i01",
 29: "10.1124/jpet.300.1.195", 30: "10.18637/jss.v067.i01", 31: "10.18637/jss.v082.i13",
 32: "10.18637/jss.v033.i07", 34: "10.1007/978-3-319-24277-4",
}
NEW = {
 "cellHTS": "Boutros Bras Huber Analysis of cell-based RNAi screens Genome Biology 2006",
 "cellHTS2web": "Pelz Gilsdorf Boutros web cellHTS2 web-application analysis high-throughput screening data BMC Bioinformatics 2010",
 "makarenkov2007": "Makarenkov Zentilli Kevorkov An efficient method for the detection and elimination of systematic error in high-throughput screening Bioinformatics 2007",
 "dragiev2011": "Dragiev Nadon Makarenkov Systematic error detection in experimental high-throughput screening BMC Bioinformatics 2011",
 "mazoure2017": "Mazoure Nadon Makarenkov Identification and correction of spatial bias are essential for obtaining quality data in high-throughput screening technologies Scientific Reports 2017",
 "mpindi2015": "Mpindi Impact of normalization methods on high-throughput screening data with high hit rates and drug testing with dose-response data Bioinformatics 2015",
 "smyth2004": "Smyth Linear models and empirical Bayes methods for assessing differential expression in microarray experiments 2004",
 "ritchie2015": "Ritchie Phipson limma powers differential expression analyses for RNA-sequencing and microarray studies Nucleic Acids Research 2015",
 "phipson2016": "Phipson Lee Majewski Robust hyperparameter estimation protects against hypervariable genes Annals of Applied Statistics 2016",
 "zhang2011": "Zhang Illustration of SSMD z score SSMD* z* score and t statistic for hit selection in RNAi high-throughput screens J Biomol Screen 2011",
 "qurve": "Wirth Funk Donati Nikel QurvE user-friendly software for the analysis of biological growth and fluorescence data Nature Protocols 2023",
 "amiga": "Midani Collins Britton AMiGA software for automated analysis of microbial growth assays mSystems 2021",
 "precog": "Fernandez-Ricaud PRECOG a tool for automated extraction and visualization of fitness components in microbial growth phenomics BMC Bioinformatics 2016",
 "scanomatic": "Zackrisson Scan-o-matic high-resolution microbial phenomics at a massive scale G3 2016",
 "jung2015": "Jung Christian Kay Skupin Linster Protocols and programs for high-throughput growth and aging phenotyping in yeast PLoS One 2015",
 "warringer2003": "Warringer Blomberg Automated screening in environmental arrays allows analysis of quantitative phenotypic profiles in Saccharomyces cerevisiae Yeast 2003",
 "gcplyr": "Blazanin gcplyr an R package for microbial growth curve data analysis BMC Bioinformatics 2024",
 "kevorkov2005": "Kevorkov Makarenkov Statistical analysis of systematic errors in high-throughput screening J Biomol Screen 2005",
 "brideau_check": "Brideau Gunter Pikounis Liaw Improved statistical methods for hit selection in high-throughput screening",
 "zwietering_check": "Zwietering Modeling of the bacterial growth curve Applied and Environmental Microbiology 1990",
 "chaudhry_dashing": "Dashing Growth Curves a web application for rapid and interactive analysis of microbial growth curves BMC Bioinformatics 2023",
 "malo2006_check": "Malo Hanley Cerquozzi Pelletier Nadon Statistical practice in high-throughput screening data analysis",
 "lazic2010": "Lazic The problem of pseudoreplication in neuroscientific studies BMC Neuroscience 2010",
 "hurlbert1984": "Hurlbert Pseudoreplication and the design of ecological field experiments Ecological Monographs 1984",
 "gelman_bayes_screen": "Bayesian hierarchical model high-throughput screening hit selection shrinkage",
 "prestwick_yeast": "Prestwick Chemical Library screen Saccharomyces cerevisiae growth inhibition repurposing",
 "amiodarone": "Courchesne Characterization of a novel broad-based fungicidal activity for the antiarrhythmic drug amiodarone",
 "vaux_replicates": "Vaux Fidler Cumming Replicates and repeats what is the difference and is it significant EMBO Reports 2012",
}

def get(url):
    req = urllib.request.Request(url, headers={"User-Agent": "ref-check (mailto:none@example.org)"})
    with urllib.request.urlopen(req, timeout=30) as r:
        return json.load(r)

def fmt(it):
    au = it.get("author", [])
    a = ", ".join(f"{x.get('family','')} {''.join(p[0] for p in x.get('given','').replace('-', ' ').split())}" for x in au[:7])
    if len(au) > 6: a += ", et al."
    yr = (it.get("issued", {}).get("date-parts") or [[None]])[0][0]
    return (f"{a}. {(it.get('title') or [''])[0]}. {(it.get('container-title') or [''])[0]}. {yr};"
            f"{it.get('volume','')}({it.get('issue','')}):{it.get('page', it.get('article-number',''))}. doi:{it.get('DOI')}")

out = {}
mode = sys.argv[1] if len(sys.argv) > 1 else "all"
if mode in ("all", "old"):
    for k, doi in OLD.items():
        try:
            it = get("https://api.crossref.org/works/" + urllib.parse.quote(doi))["message"]
            print(f"[{k}] OK  {fmt(it)}")
        except Exception as e:
            print(f"[{k}] FAIL {doi}: {e}")
        time.sleep(0.3)
if mode in ("all", "new"):
    for k, q in NEW.items():
        try:
            items = get("https://api.crossref.org/works?rows=2&query.bibliographic=" + urllib.parse.quote(q))["message"]["items"]
            for it in items[:2]:
                print(f"[{k}] {fmt(it)}")
        except Exception as e:
            print(f"[{k}] FAIL: {e}")
        time.sleep(0.3)
