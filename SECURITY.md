# Security

## Supported versions

Fixes are made for the latest release.

## Reporting a vulnerability

Please use GitHub's private vulnerability reporting ("Security" tab, "Report a vulnerability")
and not a public issue. Include the version, a minimal input file and what happens.

## Scope

PhyloCompare reads local files, writes to the chosen output folder and makes no network
connections. Points that matter when handling files from others:

- Labels are escaped in HTML and Markdown reports.
- phyloXML files with entity declarations are rejected.
- YAML configuration is read with the safe loader.
- Compressed files are unpacked in memory without a size limit. Do not run the program on
  archives from untrusted sources in an unattended service.
