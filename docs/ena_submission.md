# Submitting an annotation to ENA

How to deposit a Paludamentum annotation at the European Nucleotide Archive
(ENA), for one genome or for many. The genome assembly has to be public in
INSDC (ENA, GenBank, DDBJ) already, and it does not have to be yours. ENA calls
this *decoupled annotation*: you submit a GFF3 file that refers to the
accession of the assembly.

The guide is based on the submission of our own vertebrate annotations in
December 2026 with Webin-CLI 11.0.0. ENA's own page is
[How to submit GFF3 annotation](https://ena-docs.readthedocs.io/en/latest/submit/gff3.html).
What the converter changes in the GFF3 is described in
[postprocessing.md](postprocessing.md#gff3-for-ena-submission).

## Before you start

| You need | Notes |
| --- | --- |
| a Webin account | register in the [Webin Portal](https://www.ebi.ac.uk/ena/submit/webin/login). ENA recommends one account per research group. The centre name stays on everything submitted under it |
| a study of your own | also for an assembly submitted by somebody else |
| one locus tag prefix per assembly | registered with the study |
| the NCBI assembly report | `*_assembly_report.txt` from the NCBI FTP folder of the assembly. It translates sequence names to GenBank accessions |
| Java and Webin-CLI | the jar from the [Webin-CLI releases](https://github.com/enasequence/webin-cli/releases) |

## 1. Register the study

In the Webin Portal choose *Register Study*.

- **Set the release date yourself.** Our study was registered with a release
  date only three days ahead. Once the date has passed, you cannot make the
  study private again, and everything submitted to it later becomes public
  after processing. The date can be at most two years ahead.
- **Tick "Will you provide functional genome annotation?"**, also for a purely
  structural annotation. This opens the field for the locus tag prefixes.
- **Choose the prefixes yourself**: 3 to 12 upper-case letters or digits,
  starting with a letter, for example `ABCD001`, `ABCD002`, ... for a series.
  A prefix belongs to one study only and can be used 24 hours after its
  registration.

The study accession starts with `PRJEB`. Use it in the manifests and in the
paper.

## 2. Check the sequence names

ENA knows only the sequences of the GenBank assembly (`GCA_...`).

| Genome of the run | What to do |
| --- | --- |
| GenBank assembly (GCA) | names are right already. The assembly report is still useful, as the converter then checks the sequence lengths |
| RefSeq assembly (GCF; `NC_...`, `NW_...`) | the assembly report is required |

Three things to know about RefSeq assemblies:

- **RefSeq can contain sequences that GenBank does not have**, typically the
  mitochondrion. Genes on them cannot be submitted, and the converter stops
  with `has no GenBank accession`. This affected 21 of our 119 RefSeq
  assemblies, with 25 genes in total. Section 3 shows how to leave them out.
- **The version numbers can differ.** The GenBank counterpart of `GCF_x.1` can
  be `GCA_x.2`. Do not derive it from the name, take the line
  `# GenBank assembly accession` of the assembly report.
- **A GCA and a GCF assembly can be the same GenBank assembly.** If you
  annotated both, both annotations have the same `PRIMARY_ID`. ENA's
  documentation does not mention this case. ENA accepted and published both of
  ours as separate analyses. Give them different `NAME`s, and name the annotated
  assembly (GCA or GCF) in the description.

## 3. Convert the GFF3

From the results of a finished run:

```bash
paludamentum ena results/ --locus_tag_prefix ABCD001 --taxid 7918 \
    --assembly_report GCF_000242695.1_assembly_report.txt
```

This writes `results/ena/paludamentum.ena.gff3`, a table from gene IDs to locus
tags and a report. Look at the report: complete CDS shorter than 25 amino acids
without evidence are left out, because ENA rejects them.

If genes lie on sequences that are not in GenBank, remove them first and call
the converter directly:

```bash
awk -F'\t' 'NR==FNR {if (!/^#/ && $5 == "na") drop[$7]; next} !($1 in drop)' \
    GCF_000242695.1_assembly_report.txt results/paludamentum.gff3 > genbank.gff3

mkdir -p results/ena
python3 bin/gff3_to_ena.py --gff3 genbank.gff3 --genome genome.fa.gz \
    --locus-tag-prefix ABCD001 --taxid 7918 \
    --assembly-report GCF_000242695.1_assembly_report.txt \
    --gene-support results/qc/gene_support.tsv \
    --software-versions results/qc/software_versions.tsv \
    -o results/ena/paludamentum.ena.gff3 \
    --id-map results/ena/paludamentum.ena.ids.tsv \
    --report results/ena/paludamentum.ena.report.txt
```

The Paludamentum version in `software_versions.tsv` ends up in the
`inference` of every CDS, so it should be the version that made the gene set.

Webin-CLI accepts only compressed files, although the example on ENA's page
shows a plain `.gff3`:

```bash
gzip -n results/ena/paludamentum.ena.gff3
```

## 4. Write the manifest

`manifest.txt`, with a tab between field and value:

```
NAME	Paludamentum_GCF_000242695.1
STUDY	PRJEBxxxxxx
ANALYSIS_TYPE	DECOUPLED_ANNOTATION
PRIMARY_ID	GCA_000242695.1
GFF3	paludamentum.ena.gff3.gz
DESCRIPTION	Paludamentum v0.7.1 gene annotation of Lepisosteus oculatus (GCF_000242695.1)
```

- `NAME` must be unique for each submission.
- `PRIMARY_ID` is always a GCA accession, the `assembly_accession` in the report
  of the converter.
- `DESCRIPTION` is optional for ENA, but **always write the species, the
  assembly and the Paludamentum version into it**. It is shown at the top of the
  public page. Webin-CLI has no field for the species, and it makes the title
  from `NAME`, so without the description the page does not say which organism
  was annotated. [Section 6](#6-add-the-species) adds the rest after the
  submission.

## 5. Validate and submit

Put the Webin password into a file that only you can read
(`chmod 600 ~/.webin_pw`), so that it does not end up in the shell history.
Then, in the folder of the manifest:

```bash
W="java -jar webin-cli-11.0.0.jar -context annotation -manifest manifest.txt \
   -userName Webin-XXXXX -passwordFile $HOME/.webin_pw -outputDir ."
$W -validate     # submits nothing
$W -submit       # the real submission
```

- Validation took less than a minute for annotations of about 20,000 genes.
  Warnings such as `EXON_LENGTH` (very short exons) and `CDS_INTRON_LENGTH` do
  not prevent the submission. They are listed in
  `annotation/<NAME>/validate/*.report`.
- `-submit -test` is meant for a trial on ENA's test server. For us it failed
  with an undetermined server error (HTTP 500), while the real submission of
  the same files worked. With several annotations, submit one or two first.
- The result is an analysis accession (`ERZ...`). It confirms that ENA has
  received the file, and processing follows afterwards. ENA asks to allow up to
  48 hours until data are visible in a public study. Ours were public within a
  day.

## 6. Add the species

**After a submission with Webin-CLI, ENA shows neither the scientific name nor
the taxonomy ID of the annotated genome.** ENA takes both from a linked sample,
and the manifest for annotations has no field for a sample. The `##species` line
in the GFF3 does not help. In December 2026 the fields were empty for all
247 decoupled annotations we found at ENA, 19 of them not from this study.

Once the annotation is public, change its entry: link the BioSample of the
assembly (it is in the assembly report) and put the species into the title. The
annotation file stays as it is, and the `ERZ` accession too. `add_species.py`
does this for one or many annotations. It needs

- `assemblies.tsv`, the table described under [Many assemblies](#many-assemblies)
  (one line for one genome; only the columns assembly and species are used),
- `accessions.tsv` with assembly and `ERZ` accession, separated by a tab
  (`ena_submit.sh` below writes it),
- the assembly reports as `reports/<assembly>.txt`.

```python
"""add_species.py <assembly>... : link the sample of the assembly, species in the title"""
import base64, os, re, sys, urllib.error, urllib.request, uuid
import xml.etree.ElementTree as ET

WEBIN = "Webin-XXXXX"
ENA = "https://www.ebi.ac.uk/ena/submit/drop-box"
MODIFY = "<SUBMISSION><ACTIONS><ACTION><MODIFY/></ACTION></ACTIONS></SUBMISSION>"
password = open(os.path.expanduser("~/.webin_pw")).readline().rstrip("\r\n")
login = "Basic " + base64.b64encode(f"{WEBIN}:{password}".encode()).decode()

def table(path):
    return [line.rstrip("\r\n").split("\t") for line in open(path) if line.strip()]

def call(path, body=None, ctype="text/xml"):
    request = urllib.request.Request(f"{ENA}/{path}", body, {
        "Authorization": login, "Accept": "application/xml", "Content-Type": ctype})
    try:
        with urllib.request.urlopen(request, timeout=300) as answer:
            return answer.read().decode()
    except urllib.error.HTTPError as error:
        sys.exit(f"HTTP {error.code}: {error.read().decode(errors='replace')[:500]}")

def modify(old, title, sample):
    new = ET.Element("ANALYSIS", accession=old.get("accession"), alias=old.get("alias"))
    ET.SubElement(new, "TITLE").text = title
    ET.SubElement(new, "DESCRIPTION").text = old.findtext("DESCRIPTION")
    ET.SubElement(new, "STUDY_REF", accession=old.find("STUDY_REF").get("accession"))
    if sample:
        ET.SubElement(new, "SAMPLE_REF", accession=sample)
    new.extend([old.find("ANALYSIS_TYPE"), old.find("FILES")])
    xml = "<ANALYSIS_SET>" + ET.tostring(new, encoding="unicode") + "</ANALYSIS_SET>"
    limit = uuid.uuid4().hex
    body = "".join(f'--{limit}\r\nContent-Disposition: form-data; name="{name}"; '
                   f'filename="{name}.xml"\r\nContent-Type: text/xml\r\n\r\n{part}\r\n'
                   for name, part in (("SUBMISSION", MODIFY), ("ANALYSIS", xml)))
    receipt = call("submit/", (body + f"--{limit}--\r\n").encode(),
                   f"multipart/form-data; boundary={limit}")
    errors = re.findall(r"<ERROR>(.*?)</ERROR>", receipt, re.S)
    return re.search(r'<RECEIPT[^>]*success="true"', receipt) is not None, errors or [receipt[:500]]

species = {row[1]: row[3] for row in table("assemblies.tsv")}
erz = {row[0]: row[1] for row in table("accessions.tsv")}
for assembly in sys.argv[1:]:
    if species[assembly] in ("", "NA"):
        sys.exit(f"{assembly}: no species name in assemblies.tsv")
    found = re.search(r"^# *BioSample: *(SAM\w+)", open(f"reports/{assembly}.txt").read(), re.M)
    sample = found[1] if found else None
    old = ET.fromstring(call(f"analyses/{erz[assembly]}")).find("ANALYSIS")
    title = f"Paludamentum annotation of {species[assembly]} ({assembly})"
    ok, errors = modify(old, title, sample)
    if not ok and sample and all(e.strip().startswith("Sample:") for e in errors):
        print(f"{assembly}: ENA refuses {sample}: {' | '.join(errors)}")
        sample = None
        ok, errors = modify(old, title, sample)
    if not ok:
        sys.exit(f"{assembly}: FAILED: {' | '.join(errors)}")
    print(f"{assembly}: updated" + ("" if sample else ", title only"), flush=True)
```

```bash
python3 add_species.py GCF_000242695.1             # try one first
python3 add_species.py $(cut -f1 accessions.tsv)
```

- **Look at the page of the first one** before you change the others. Title and
  description change within minutes. The table with the columns *Tax Id* and
  *Scientific Name* comes from a separate index that is updated later. When this
  was written (29 December 2026, the day of our update), these columns were
  still empty for our entries, so we cannot say yet whether the sample link
  fills them.
- **ENA checks the linked sample against its current rules**, also if it belongs
  to somebody else. Older samples can lack attributes that are mandatory now,
  such as the collection date. The script then changes only the title.
- **A few samples are not at ENA at all** (2 of 174 in our case). If ENA
  rejects such a link with another message, the script stops. Remove the
  `BioSample` line from the report in `reports/` and run it again for this
  assembly.
- Use the endpoint `drop-box/submit/` as in the script. Our attempt through the
  queue (`webin-v2/submit/queue`), with a longer form of the XML, failed with an
  internal error of the server (`AnalysisTypeInfo ... is null`).

## Many assemblies

We used one study with one prefix per assembly. The scripts below work on a
table `assemblies.tsv` with a tab between the columns and no header:

```
ABCD001	GCF_000242695.1	7918	Lepisosteus oculatus	/path/to/results	/path/to/genome.fa.gz
```

The columns are prefix, assembly, taxonomy ID, species, output directory of the
run and genome. The assembly reports are in `reports/<assembly>.txt`.

Check that every line has a species name. One of ours had `NA` there, and the
public description became "gene annotation of NA". `convert.sh` below stops in
this case.

### Add the prefixes to the study

Instead of typing hundreds of prefixes into the portal, download the study as
XML, add the prefixes and send it back with the action `MODIFY`. The new XML
replaces the old one, so it must contain title, description and *all* prefixes,
including those registered before. `study_xml.py`:

```python
"""study_xml.py <study XML from ENA> <assemblies.tsv> > study.xml"""
import sys
import xml.etree.ElementTree as ET

old = ET.parse(sys.argv[1]).getroot().find("PROJECT")
new = ET.Element("PROJECT", accession=old.get("accession"), alias=old.get("alias"))
for tag in ("NAME", "TITLE", "DESCRIPTION"):
    ET.SubElement(new, tag).text = old.findtext(tag)
prefixes = [e.text for e in old.iter("LOCUS_TAG_PREFIX")]
prefixes += [line.split("\t")[0] for line in open(sys.argv[2]) if line.strip()]
seq = ET.SubElement(ET.SubElement(new, "SUBMISSION_PROJECT"), "SEQUENCING_PROJECT")
for prefix in dict.fromkeys(prefixes):
    ET.SubElement(seq, "LOCUS_TAG_PREFIX").text = prefix
root = ET.Element("WEBIN")
actions = ET.SubElement(ET.SubElement(ET.SubElement(root, "SUBMISSION_SET"), "SUBMISSION"), "ACTIONS")
ET.SubElement(ET.SubElement(actions, "ACTION"), "MODIFY")
ET.SubElement(root, "PROJECT_SET").append(new)
ET.indent(root)
print(ET.tostring(root, encoding="unicode"))
```

For a public study the XML is at
`https://www.ebi.ac.uk/ena/browser/api/xml/PRJEBxxxxxx`. For a private one use
the Webin Portal. Check `study.xml` before sending it (curl asks for the
password):

```bash
python3 study_xml.py study_ena.xml assemblies.tsv > study.xml
curl -u Webin-XXXXX -X POST -H 'Accept: application/json' -H 'Content-Type: application/xml' \
    --data-binary @study.xml https://www.ebi.ac.uk/ena/submit/webin-v2/submit/queue
```

ENA puts the request into a queue and returns a submission ID (`ERA...`). Ask
for the result with this ID:

```bash
curl -u Webin-XXXXX -H 'Accept: application/xml' \
    https://www.ebi.ac.uk/ena/submit/webin-v2/submit/poll/ERAxxxxxxxx
```

As long as ENA is still working on it, the answer has the HTTP status 202 (add
`-i` to see it) and no receipt. The receipt must say `success="true"`. The new prefixes can be used after 24 hours.

Use the queue for long lists. The endpoint that answers directly
(`drop-box/submit/`) stopped with an HTTP 500 error page after 5 minutes, already
with 50 prefixes. In the queue, a request with 272 prefixes needed more than 5
minutes. ENA ends queued requests after 10 minutes, so split longer lists into
several requests, each with all prefixes of the one before.

### Convert all annotations

`convert.sh` converts line `$1` of the table and writes the manifest. It runs
on one CPU core and suits a job array. None of our 270 cluster jobs, with
genomes of up to 46 Gb, took more than 10 minutes.

```bash
#!/usr/bin/env bash
# convert.sh <line of assemblies.tsv>
set -euo pipefail
STUDY=PRJEBxxxxxx
PALUDAMENTUM=/path/to/Paludamentum
VERSION=0.7.1    # Paludamentum version that made the gene sets
IFS=$'\t' read -r PREFIX ACC TAXID SPECIES RESULTS GENOME < <(sed -n "${1}p" assemblies.tsv)
case $SPECIES in ""|NA) echo "$ACC: no species name in assemblies.tsv" >&2; exit 1 ;; esac
OUT=out/$ACC
mkdir -p "$OUT"; rm -f "$OUT/done"

# leave out genes on sequences without a GenBank accession
awk -F'\t' 'NR==FNR {if (!/^#/ && $5 == "na") drop[$7]; next} !($1 in drop)' \
    "reports/$ACC.txt" "$RESULTS/paludamentum.gff3" > "$OUT/in.gff3"
python3 "$PALUDAMENTUM/bin/gff3_to_ena.py" --gff3 "$OUT/in.gff3" --genome "$GENOME" \
    --locus-tag-prefix "$PREFIX" --taxid "$TAXID" --assembly-report "reports/$ACC.txt" \
    --gene-support "$RESULTS/qc/gene_support.tsv" \
    --software-versions "$RESULTS/qc/software_versions.tsv" \
    -o "$OUT/$ACC.ena.gff3" --id-map "$OUT/$ACC.ids.tsv" --report "$OUT/$ACC.report.txt"
rm "$OUT/in.gff3"
gzip -nf "$OUT/$ACC.ena.gff3"

GCA=$(awk '$1 == "assembly_accession" {print $2}' "$OUT/$ACC.report.txt")
{
    printf 'NAME\tPaludamentum_%s\n' "$ACC"
    printf 'STUDY\t%s\n' "$STUDY"
    printf 'ANALYSIS_TYPE\tDECOUPLED_ANNOTATION\n'
    printf 'PRIMARY_ID\t%s\n' "$GCA"
    printf 'GFF3\t%s.ena.gff3.gz\n' "$ACC"
    printf 'DESCRIPTION\tPaludamentum v%s gene annotation of %s (%s)\n' "$VERSION" "$SPECIES" "$ACC"
} > "$OUT/manifest.txt"
touch "$OUT/done"
```

With Slurm:

```bash
sbatch --array=1-$(wc -l < assemblies.tsv)%40 --mem=24G --time=12:00:00 \
    --wrap 'bash convert.sh $SLURM_ARRAY_TASK_ID'
```

### Validate and submit all annotations

`ena_submit.sh` keeps the accessions in `accessions.tsv`, does not submit an
assembly twice and stops at the first failed submission. In that case, check in
the Webin Portal whether ENA has registered the annotation before you try again.

```bash
#!/usr/bin/env bash
# ena_submit.sh validate|submit <assembly>...
set -uo pipefail
WEBIN=Webin-XXXXX
JAR=$PWD/webin-cli-11.0.0.jar
MODE=${1:?validate or submit}; shift
case $MODE in validate|submit) ;; *) echo "validate or submit"; exit 1 ;; esac
touch accessions.tsv
for a in "$@"; do
    [ -f "out/$a/done" ] || { echo "$a: not converted"; continue; }
    if [ "$MODE" = submit ] && grep -q "^$a"$'\t' accessions.tsv; then
        echo "$a: already submitted"; continue
    fi
    log=out/$a/$MODE.log
    (cd "out/$a" && java -jar "$JAR" -context annotation -manifest manifest.txt \
        -userName "$WEBIN" -passwordFile ~/.webin_pw -outputDir . "-$MODE") > "$log" 2>&1
    rc=$?
    if [ "$MODE" = validate ]; then
        if [ $rc = 0 ]; then echo "$a: valid"; else echo "$a: FAILED, see $log"; fi
        continue
    fi
    erz=$(grep -oE 'ERZ[0-9]+' "$log" | tail -1)
    if [ $rc = 0 ] && [ -n "$erz" ]; then
        printf '%s\t%s\n' "$a" "$erz" >> accessions.tsv
        echo "$a: $erz"
    else
        echo "$a: FAILED, see $log"; exit 1
    fi
done
```

```bash
bash ena_submit.sh validate $(cut -f2 assemblies.tsv)
bash ena_submit.sh submit $(cut -f2 assemblies.tsv | head -2)   # a pilot first
```

When the pilot is public, [add the species](#6-add-the-species) to it and look
at its page. Then submit the others and do the same for them.

## Problems we ran into

| Message or symptom | Cause and solution |
| --- | --- |
| `Invalid GFF3 file suffix` | the GFF3 must be compressed (`.gff3.gz` or `.gff3.bz2`) |
| `sequence ... has no GenBank accession` (converter) | the sequence exists only in RefSeq, see [section 3](#3-convert-the-gff3) |
| `sequence name ... is a RefSeq accession` (converter) | give `--assembly_report` |
| `An undetermined error occurred` (HTTP 500) with `-submit -test` | test server, see [section 5](#5-validate-and-submit) |
| HTML error page instead of a receipt when adding prefixes | the request took too long, use the [queue](#add-the-prefixes-to-the-study) |
| scientific name and taxonomy ID are missing on the ENA page | Webin-CLI cannot give them, see [section 6](#6-add-the-species) |
| `Sample: ...; must have required property ...` when adding the species | the sample of the assembly lacks attributes that ENA requires now, see [section 6](#6-add-the-species) |
| `AnalysisTypeInfo ... is null` when changing an annotation | use `drop-box/submit/` instead of the queue, see [section 6](#6-add-the-species) |
| the study is public too early | the release date has passed. Only ENA's helpdesk can suppress it temporarily |
| the `ERZ` accession is not found in the ENA Browser | processing and indexing are not finished, allow up to 48 hours |
