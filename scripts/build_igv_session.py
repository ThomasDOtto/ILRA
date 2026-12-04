#!/usr/bin/env python3
"""Generate a pre-configured IGV session XML (<name>_igv_session.xml) for ILRA v2.0."""

import argparse
import glob
import os
from xml.sax.saxutils import quoteattr


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--outdir", required=True)
    ap.add_argument("--name", required=True)
    ap.add_argument("--reference", default="")
    ap.add_argument("--gff", default="")
    args = ap.parse_args()

    asm_fa = os.path.join(args.outdir, f"{args.name}.ILRA.fasta")
    if not os.path.isfile(asm_fa):
        return

    qc_dir = os.path.join(args.outdir, "QC_and_others")
    os.makedirs(qc_dir, exist_ok=True)
    xml_path = os.path.join(qc_dir, f"{args.name}_igv_session.xml")

    tracks = []
    for gff in sorted(glob.glob(os.path.join(args.outdir, "3.ABACAS2", "*.contigs.gff"))):
        rel = os.path.relpath(gff, qc_dir).replace(os.sep, "/")
        tracks.append((f"ABACAS2 Contig Placement ({os.path.basename(gff)})", rel))

    for vcf in sorted(glob.glob(os.path.join(args.outdir, "4.pilon", "iter_*", "*.vcf*"))):
        if vcf.endswith((".tbi", ".csi", ".idx")):
            continue
        rel = os.path.relpath(vcf, qc_dir).replace(os.sep, "/")
        tracks.append((f"Pilon Variants ({os.path.basename(vcf)})", rel))

    res_xml = "\n".join(
        f"        <Resource name={quoteattr(lbl)} path={quoteattr(rpath)}/>" for lbl, rpath in tracks
    )
    trk_xml = "\n".join(
        f"        <Track altColor=\"0,0,178\" color=\"0,0,178\" displayMode=\"COLLAPSED\" id={quoteattr(rpath)} name={quoteattr(lbl)} visible=\"true\"/>"
        for lbl, rpath in tracks
    )
    genome_rel = f"../{args.name}.ILRA.fasta"
    xml_doc = f"""<?xml version="1.0" encoding="UTF-8" standalone="no"?>
<Session genome={quoteattr(genome_rel)} hasGeneTrack="false" hasSequenceTrack="true" version="8">
    <Resources>
{res_xml}
    </Resources>
    <Panel height="520" name="FeaturePanel" width="1200">
        <Track attributeKey="Reference sequence" clazz="org.broad.igv.track.SequenceTrack" fontSize="10" id="Reference sequence" name="Reference sequence" visible="true"/>
{trk_xml}
    </Panel>
</Session>
"""
    with open(xml_path, "w", encoding="utf-8") as fh:
        fh.write(xml_doc)
    print(f"Wrote pre-configured IGV session: {xml_path}")


if __name__ == "__main__":
    main()
