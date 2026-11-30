"""Export review6 manuscript, supplement, and Chinese clinical-results audit."""
from pathlib import Path


ROOT = Path(__file__).resolve().parents[1]
source = (ROOT / "scripts" / "126_export_review5_documents.py").read_text(encoding="utf-8")
source = source.replace("Path('manuscript/review5')", "Path('manuscript/review6')")
source = source.replace("FSHB_review5_revised", "FSHB_review6_revised")
source = source.replace("FSHB_review5_supplement", "FSHB_review6_supplement")
source = source.replace("M['main_text_words_excluding_abstract_refs_legends']=4891", "M['main_text_words_excluding_abstract_refs_legends']=4896")
source = source.replace("M['reference_count']=37", "M['reference_count']=44")
source = source.replace("M['supplementary_table_families']=30", "M['supplementary_table_families']=40")

namespace = {"__name__": "__review6_export__", "__file__": str(ROOT / "scripts" / "126_export_review5_documents.py")}
exec(compile(source, namespace["__file__"], "exec"), namespace)

# Export the transparent, Chinese-language results triage as a separate document.
out = ROOT / "manuscript" / "review6"
audit_source = (out / "本轮临床扩展结果_阳性与未入正文结果.md").read_text(encoding="utf-8")
audit_doc = namespace["newdoc"]()
for block_text in audit_source.strip().split("\n\n"):
    namespace["block"](audit_doc, block_text)
audit_doc.core_properties.title = "本轮临床扩展结果：正文结果与未入正文结果"
audit_doc.save(out / "本轮临床扩展结果_阳性与未入正文结果.docx")

print("review6 document export complete")
