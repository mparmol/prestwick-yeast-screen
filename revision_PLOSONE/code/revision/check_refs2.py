import json, time, urllib.request, urllib.parse, sys
Q = {
 "couplan2011": "Couplan yeast-based assay identifies drugs active against human mitochondrial disorders PNAS 2011",
 "tebbets2012": "Tebbets Identification and characterization of antifungal compounds using a Saccharomyces cerevisiae reporter bioassay PLoS One 2012",
 "vaux2012": "Vaux Fidler Cumming Replicates and repeats what is the difference and is it significant EMBO Reports 2012",
 "stokes2019": "Stokes Mechanism-guided screen repurposing approved drugs Candida albicans yeast library",
 "siles2013": "Siles Prestwick Chemical Library screen antifungal Candida albicans repurposing",
 "wiederhold2017": "Wiederhold Repurposing drug library screen antifungal activity Candida 2017",
 "kim2019": "screening FDA-approved drug library Saccharomyces cerevisiae growth inhibition",
 "hurlbert": "Hurlbert Pseudoreplication and the Design of Ecological Field Experiments",
 "bray2016": "Bray Singh Cell Painting morphological profiling assay",
 "caicedo2017": "Caicedo Data-analysis strategies for image-based cell profiling Nature Methods 2017",
 "goktug2013": "Goktug Chen Data analysis approaches in high throughput screening 2013",
 "zhang2008ssmd": "Zhang Novel analytic criteria and effective plate designs for quality control in genome-scale RNAi screens J Biomol Screen 2008",
 "buchser_assay_guidance": "Assay Guidance Manual Assay Operations for SAR Support Iversen",
 "lachmann_edge": "edge effect microplate evaporation yeast growth 96-well",
 "mohammadi_icc": "Koo Li A Guideline of Selecting and Reporting Intraclass Correlation Coefficients for Reliability Research 2016",
 "storey2003": "Storey Tibshirani Statistical significance for genomewide studies PNAS 2003",
 "fanelli_benjamini": "Benjamini Yekutieli The control of the false discovery rate in multiple testing under dependency 2001",
 "efron2004": "Efron Large-scale simultaneous hypothesis testing the choice of a null hypothesis JASA 2004",
}
def get(url):
    req = urllib.request.Request(url, headers={"User-Agent": "ref-check (mailto:none@example.org)"})
    with urllib.request.urlopen(req, timeout=30) as r:
        return json.load(r)
for k, q in Q.items():
    try:
        items = get("https://api.crossref.org/works?rows=3&query.bibliographic=" + urllib.parse.quote(q))["message"]["items"]
        for it in items[:3]:
            au = it.get("author", [])
            a = ", ".join(f"{x.get('family','')} {''.join(p[0] for p in x.get('given','').replace('-', ' ').split())}" for x in au[:6])
            yr = (it.get("issued", {}).get("date-parts") or [[None]])[0][0]
            print(f"[{k}] {a}{' et al.' if len(au) > 6 else ''}. {(it.get('title') or [''])[0]}. {(it.get('container-title') or [''])[0]}. {yr};{it.get('volume','')}({it.get('issue','')}):{it.get('page', '')}. doi:{it.get('DOI')}")
    except Exception as e:
        print(f"[{k}] FAIL: {e}")
    time.sleep(1.5)
