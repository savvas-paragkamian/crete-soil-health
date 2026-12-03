# 01b_download_sample_metadata.py
#
# Purpose: download the sample record of every run from ENA as XML, and turn
#          the records into one long table: one row per sample and attribute
#          (soil chemistry, coordinates, vegetation zone, ...) or link.
# Inputs:  data/metadata/filereport_read_run_PRJEB21776.tsv   column sample_accession
# Outputs: data/raw/ena_samples_xml/attributes_<sample accession>.xml
#          data/metadata/ena_isd_2016_attributes.tsv   file, TAG, VALUE, UNITS
#
# This script goes online. An XML file that is already there is kept; the
# table is written again from the XML files on disk. The table is in git, so
# the script is needed only to rebuild it from ENA.
#
# Run it by hand from the repository root:
#   python3 scripts/01b_download_sample_metadata.py > results/logs/01b_download_sample_metadata.log 2>&1

import csv
import os
import time
import urllib.request
import xml.etree.ElementTree as ET

file_report = "data/metadata/filereport_read_run_PRJEB21776.tsv"
xml_dir = "data/raw/ena_samples_xml"
attributes_table = "data/metadata/ena_isd_2016_attributes.tsv"
ena_xml_address = "https://www.ebi.ac.uk/ena/browser/api/xml/"

# 1. The sample accessions of the project ----
with open(file_report) as report:
    rows = list(csv.DictReader(report, delimiter="\t"))
sample_accessions = [row["sample_accession"] for row in rows]
print("sample accessions:", len(sample_accessions))

# 2. One XML record per sample ----
os.makedirs(xml_dir, exist_ok=True)
for accession in sample_accessions:
    xml_file = os.path.join(xml_dir, "attributes_" + accession + ".xml")
    if os.path.exists(xml_file):
        continue
    address = ena_xml_address + accession + "?download=true&includeLinks=true"
    with urllib.request.urlopen(address, timeout=60) as response:
        record = response.read()
    # The file gets its name only when the record is complete.
    with open(xml_file + ".part", "wb") as part_file:
        part_file.write(record)
    os.rename(xml_file + ".part", xml_file)
    print("downloaded:", accession)
    time.sleep(1)

# 3. The long table ----
# In a record, an attribute is a TAG followed by its VALUE and sometimes its
# UNITS; a link is a DB followed by its ID. Each becomes one row, with the
# name of the XML file first.
table_rows = []
for xml_name in sorted(os.listdir(xml_dir)):
    if not xml_name.endswith(".xml"):
        continue
    root = ET.parse(os.path.join(xml_dir, xml_name)).getroot()

    for link in root.findall("./SAMPLE/SAMPLE_LINKS/SAMPLE_LINK/XREF_LINK"):
        table_rows.append([xml_name] + [element.text for element in link])

    for attribute in root.findall("./SAMPLE/SAMPLE_ATTRIBUTES/SAMPLE_ATTRIBUTE"):
        table_rows.append([xml_name] + [element.text for element in attribute])

with open(attributes_table, "w", newline="") as table_file:
    writer = csv.writer(table_file, delimiter="\t")
    writer.writerow(["file", "TAG", "VALUE", "UNITS"])
    writer.writerows(table_rows)
print("rows written:", len(table_rows), "to", attributes_table)
