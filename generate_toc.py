#!/usr/bin/env python
"""
This script quickly parses through all of the github markdown files (ending in
.md) and parses out all of the headers, secondary headers, and tertiary headers
and arranges them into a nested bullet list that preserves the document
structure. The TOC entries are hyperlinks into the page where that section
starts.

It adds the table of contents to the top of each page followed by a horizontal
rule to separate it from the rest of the text.  This script ignores and
overwrites any existing table of contents that may have been added by previous
invocations of this script.
"""

import glob

pages = glob.glob("*.md")

for page in pages:
    print 'Processing %s' % page
    # Store all of the lines
    with open(page, 'r') as f:
        lines = f.readlines()
    # Get rid of any existing TOC already present
    startline = 0
    has_toc = False
    for i, line in enumerate(lines):
        if 'Table of Contents' in line:
            has_toc = True
            continue
        if has_toc and line.strip() == '***':
            startline = i + 2
            break
    lines = lines[startline:]
    tocstring = '#### Table of Contents\n'
    inside_codeblock = False
    for line in lines:
        if line.startswith('```'):
            inside_codeblock = not inside_codeblock
            continue
        if inside_codeblock:
            continue
        if line.startswith('# '):
            label = line[1:].strip()
            url = '#' + label.lower().replace(' ', '-').replace('`', '')
            tocstring += '* [%s](%s)\n' % (label, url)
        elif line.startswith('## '):
            label = line[2:].strip()
            url = '#' + label.lower().replace(' ', '-').replace('`', '')
            tocstring += '    * [%s](%s)\n' % (label, url)
        elif line.startswith('### '):
            label = line[3:].strip()
            url = '#' + label.lower().replace(' ', '-').replace('`', '')
            tocstring += '        * [%s](%s)\n' % (label, url)
    tocstring += '\n***\n\n'

    # Now replace the file
    with open(page, 'w') as f:
        f.write(tocstring)
        for line in lines:
            f.write(line)

