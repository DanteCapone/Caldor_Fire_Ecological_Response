"""Create an editable landscape Word table from the workbook summary."""
from datetime import date
from xml.sax.saxutils import escape
from zipfile import ZIP_DEFLATED, ZipFile


def paragraph(text, bold=False, size=17):
    style = ('<w:b/>' if bold else '') + f'<w:sz w:val="{size}"/>'
    return (f'<w:p><w:pPr><w:spacing w:after="30"/></w:pPr><w:r><w:rPr>{style}</w:rPr>'
            f'<w:t>{escape(str(text))}</w:t></w:r></w:p>')


def save_word_table(sheet, path):
    widths = [1650, 1150, 800, 800, 1100, 1100, 1150, 1100, 1150, 1100, 1150, 1100, 1150]
    rows = []
    for index, cells in enumerate(sheet.rows):
        header = index == 0
        row = '<w:tr><w:trPr><w:cantSplit/>' + ('<w:tblHeader/>' if header else '') + '</w:trPr>'
        for column, (cell, width) in enumerate(zip(cells, widths)):
            value = cell.value
            if value is None:
                value = '—'
            elif isinstance(value, date):
                value = value.strftime('%Y-%m-%d')
            elif isinstance(value, (int, float)):
                value = format(value, '.4g') if column in (9, 11) else format(value, ',.2f').rstrip('0').rstrip('.')
            elif column == 1:
                value = value.replace('_', ' ')
            shade = '<w:shd w:fill="DCE9EB"/>' if header else ''
            row += (f'<w:tc><w:tcPr><w:tcW w:w="{width}" w:type="dxa"/>{shade}</w:tcPr>'
                    + paragraph(value, header or cell.font.bold) + '</w:tc>')
        rows.append(row + '</w:tr>')
    table = ('<w:tbl><w:tblPr><w:tblLayout w:type="fixed"/></w:tblPr><w:tblGrid>'
             + ''.join(f'<w:gridCol w:w="{w}"/>' for w in widths) + '</w:tblGrid>'
             + ''.join(rows) + '</w:tbl>')
    title = paragraph('Peak phytoplankton abundance and post-ignition community shares at Lake Tahoe', True, 24)
    note = paragraph('Abundance is depth-integrated (reported counting units per square metre). '
                     'Trapezoidal integration uses complete same-day profiles at 5, 20 and 40 m or 60, 75 and 90 m. '
                     'Each percentage is the taxon inventory divided by the community inventory for the same date and zone. '
                     'Post-ignition starts 14 August 2021. Bold marks a zone-specific overall abundance maximum within six months of ignition. '
                     'Each date gives the earliest tied peak. A dash indicates no qualifying pre-fire record.')
    xml = ('<w:document xmlns:w="http://schemas.openxmlformats.org/wordprocessingml/2006/main"><w:body>'
           + title + note + table + '<w:sectPr><w:pgSz w:w="15840" w:h="12240" w:orient="landscape"/>'
           '<w:pgMar w:left="720" w:right="720" w:top="720" w:bottom="720"/></w:sectPr></w:body></w:document>')
    with ZipFile(path, 'w', ZIP_DEFLATED) as out:
        out.writestr('[Content_Types].xml', '<Types xmlns="http://schemas.openxmlformats.org/package/2006/content-types"><Default Extension="rels" ContentType="application/vnd.openxmlformats-package.relationships+xml"/><Override PartName="/word/document.xml" ContentType="application/vnd.openxmlformats-officedocument.wordprocessingml.document.main+xml"/></Types>')
        out.writestr('_rels/.rels', '<Relationships xmlns="http://schemas.openxmlformats.org/package/2006/relationships"><Relationship Id="rId1" Type="http://schemas.openxmlformats.org/officeDocument/2006/relationships/officeDocument" Target="word/document.xml"/></Relationships>')
        out.writestr('word/document.xml', xml.encode('utf-8'))
