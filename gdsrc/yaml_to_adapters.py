#!/usr/bin/env python3
# yaml_to_adapters.py
#
# 生成两个 FASTA:
#   <out_prefix>_R1.fasta  (包含 sample 的 barcode1 以及 Control_sample 的 controlbarcode1)
#   <out_prefix>_R2.fasta  (包含 sample 的 barcode2 以及 Control_sample 的 controlbarcode2)
#
# FASTA headers: SampleName 和 Control_SampleName (空格会被替换为下划线)
# 这样 run_cutadapt_demux.sh 会把每个 header 的 R1/R2 adapter 配对运行 cutadapt。

import yaml
import sys
import os
import re

def sanitize_header(s):
    # remove/replace spaces and problematic chars
    s = re.sub(r'\s+', '_', s)
    s = re.sub(r'[/:\\]', '_', s)
    return s

if len(sys.argv) != 3:
    print("Usage: yaml_to_adapters.py manifest.yaml out_prefix")
    sys.exit(1)

manifest_path = sys.argv[1]
out_prefix = sys.argv[2]

with open(manifest_path) as fh:
    manifest = yaml.safe_load(fh)

samples = manifest.get('samples', {})
r1_fa = out_prefix + "_R1.fasta"
r2_fa = out_prefix + "_R2.fasta"

with open(r1_fa, 'w') as a1, open(r2_fa, 'w') as a2:
    for name, info in samples.items():
        header = sanitize_header(str(name))
        # sample barcodes
        b1 = info.get('barcode1', '')
        b2 = info.get('barcode2', '')
        # control barcodes (optional)
        cb1 = info.get('controlbarcode1', '')
        cb2 = info.get('controlbarcode2', '')

        # write sample entries if present
        if b1:
            a1.write(f">{header}\n{b1.strip()}\n")
        if b2:
            a2.write(f">{header}\n{b2.strip()}\n")

        # write control entries using header "Control_<header>" if present
        if cb1 or cb2:
            control_header = f"Control_{header}"
            if cb1:
                a1.write(f">{control_header}\n{cb1.strip()}\n")
            if cb2:
                a2.write(f">{control_header}\n{cb2.strip()}\n")

print("Wrote adapter FASTA:", r1_fa, r2_fa)
