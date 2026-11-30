"""Update the reproducible manuscript builder with verified external PCOS evidence."""
from pathlib import Path
p=Path('scripts/102_rewrite_review4_manuscript.py');s=p.read_text(encoding='utf8')
if "refs[34]=" not in s:
 def replace(a,b):
  global s
  assert s.count(a)==1,(a[:90],s.count(a));s=s.replace(a,b)
 a="refs[33]='Mulugeta A, Stacey D, Lumsden AL, et al. Protein markers of ovarian cancer and its subtypes: insights from proteome-wide Mendelian randomisation analysis. British Journal of Cancer. 2025;133(8):1208–1217. https://doi.org/10.1038/s41416-025-03143-w'"
 replace(a,a+"\nrefs[34]='Day FR, Hinds DA, Tung JY, et al. Causal mechanisms and balancing selection inferred from genetic associations with polycystic ovary syndrome. Nature Communications. 2015;6:8464. https://doi.org/10.1038/ncomms9464'")
 a='BBJ-only endometriosis and leiomyoma associations survived eight-test FDR correction, whereas cyst and prolapse comparisons were null.'
 replace(a,a+' In a published external PCOS GWAS, A increased risk (OR=1.16; P=1.3×10⁻⁹), supporting the opposite direction outside the discovery cohorts.')
 a='Another proteome-wide study implicated FSHB and RSPO3 in endometriosis [6].'
 replace(a,a+' Earlier PCOS GWASs had also established this locus [34].')
 a='Regional BBJ comparisons with European protein statistics were explicitly cross-ancestry ABF sensitivities.'
 replace(a,a+'''

To examine the opposite disease direction externally, we extracted rs11031006 from Table 1 and the cohort descriptions of Day et al. [34]. That study combined 23andMe discovery with deCODE, Rotterdam and Boston follow-up, without EstBB, FinnGen or BBJ source cohorts. Its published nonoverlapping combined estimate was counted once; the two clinical-criteria arms share deCODE cases and were not re-pooled. Published rounded ORs and CIs were preserved, without reconstructing a full-precision original SE. This was an external published-sentinel comparison, not a new GWAS or independent regional colocalization. The 2018 Cambridge PCOS resource includes EGCUT/EstBB and reuses 2015 cohorts; the 2025 European/mixed resource includes FinnGen. They were audited but not labelled fully independent (Table S28).''')
 a='Sentinel association replication therefore did not establish stringent independent regional colocalization (Figure 4B; Table S21).'
 replace(a,a+'''

An external PCOS source supported the opposite sentinel direction [34]. In Day et al.'s combined 7,229 cases and 181,645 controls, the same A allele increased PCOS odds (OR 1.16, published 95% CI 1.11–1.22; P=1.3×10⁻⁹). The 23andMe discovery and both clinical-criteria follow-up arms were directionally concordant, but their overlapping diagnostic samples were not counted independently. Thus A increased PCOS odds in an external European source while decreasing endometriosis and fibroid odds in BBJ-only data (ORs approximately 0.733 and 0.819). This extends the direction contrast beyond the original EstBB–FinnGen outcomes. It is external concordance of established sentinel associations, not a new PCOS discovery, independent support for every menstrual-absence diagnosis, or identification of a hormone mechanism (Figure 4B; Table S28; Figure S9).''')
 a='Independent KARMA protein statistics and BBJ-only endometriosis and fibroid comparisons strengthen selected directions.'
 replace(a,'Independent KARMA protein statistics strengthen the assay association. External published PCOS and BBJ-only endometriosis/fibroid comparisons additionally support opposite disease directions outside the original EstBB–FinnGen sources.')
 a='Neither recurrent diagnoses nor the two linked candidate SNPs constitute repeated independent discoveries.'
 replace(a,a+' The external PCOS comparison [34] strengthens consistency of the direction split but is a reanalysis of published evidence, not a newly discovered association or newly recruited validation cohort.')
 a='**Figure 4. External support distinguished from overlapping follow-up.**'
 replace(a,'**Figure 4. External support and opposing disease directions.**')
 a='B, All four BBJ-only diagnosis comparisons, including cyst and prolapse null results; q values use the eight-test family covering both candidates. Source coefficients and SEs are rounded.'
 replace(a,'B, Published Day2015 PCOS and all four BBJ-only comparisons, including cyst/prolapse nulls. The same A allele increases PCOS odds but decreases BBJ endometriosis/fibroid odds. PCOS uses the original rounded OR/CI on the log scale; BBJ intervals use rounded beta/SE and q values cover its eight-test family. Day2015 diagnostic arms are not double-counted.')
 a='Analysis code, provenance, checksums, allele audits, full testing families and derived matrices are supplied in the accompanying reproducibility archive.'
 replace(a,'The external PCOS source Table 1, XML and cohort audit are indexed in Table S28. '+a)
 p.write_text(s,encoding='utf8')
print('INDEPENDENT_PCOS_BUILDER_UPDATED')
