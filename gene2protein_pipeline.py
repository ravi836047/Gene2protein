"""Gene2protein pipeline for CDK2 using Ensembl REST and Python.

This script follows the same logic as the provided R code but uses
Python and standard HTTP access for a Jupyter/VS Code-only workflow.
"""

import csv
import urllib.request
import urllib.error
import json

ENSEMBL_REST = 'https://rest.ensembl.org'
HEADERS = {
    'Content-Type': 'application/json',
    'Accept': 'application/json',
}
GENE_ID = 'ENSG00000123374'


def fetch_json(url):
    req = urllib.request.Request(url, headers=HEADERS)
    with urllib.request.urlopen(req, timeout=30) as response:
        return json.load(response)


def write_csv(path, rows, fieldnames):
    with open(path, 'w', newline='', encoding='utf-8') as handle:
        writer = csv.DictWriter(handle, fieldnames=fieldnames)
        writer.writeheader()
        writer.writerows(rows)


def get_transcripts(gene_id):
    url = f'{ENSEMBL_REST}/overlap/id/{gene_id}?feature=transcript'
    return fetch_json(url)


def get_cds_exons(gene_id):
    url = f'{ENSEMBL_REST}/overlap/id/{gene_id}?feature=cds'
    return fetch_json(url)


def get_protein_length(transcript_id):
    url = f'{ENSEMBL_REST}/sequence/id/{transcript_id}?type=protein'
    req = urllib.request.Request(url, headers={'Accept': 'application/json'})
    with urllib.request.urlopen(req, timeout=30) as response:
        data = json.load(response)
    return len(data.get('seq', ''))


def main():
    print('Extracting transcripts...')
    transcripts = get_transcripts(GENE_ID)
    print(f'Transcripts fetched: {len(transcripts)}')

    print('Extracting CDS exons for mapping...')
    cds_exons = get_cds_exons(GENE_ID)
    print(f'CDS exon records fetched: {len(cds_exons)}')

    cds_by_tx = {}
    for cds in cds_exons:
        tx_id = cds.get('Parent')
        if tx_id is None:
            continue
        cds_by_tx.setdefault(tx_id, []).append(cds)

    transcript_rows = []
    for transcript in transcripts:
        tx_id = transcript['id']
        exons = cds_by_tx.get(tx_id, [])
        if exons:
            starts = [exon['start'] for exon in exons]
            ends = [exon['end'] for exon in exons]
            tx_cds_seq_start = min(starts)
            tx_cds_seq_end = max(ends)
        else:
            tx_cds_seq_start = 'NA'
            tx_cds_seq_end = 'NA'

        transcript_rows.append({
            'seqnames': transcript.get('seq_region_name'),
            'start': transcript.get('start'),
            'end': transcript.get('end'),
            'width': transcript.get('end') - transcript.get('start') + 1,
            'strand': '+' if transcript.get('strand') == 1 else '-',
            'tx_id': tx_id,
            'tx_biotype': transcript.get('biotype'),
            'tx_cds_seq_start': tx_cds_seq_start,
            'tx_cds_seq_end': tx_cds_seq_end,
            'gene_id': GENE_ID,
            'tx_name': transcript.get('external_name', tx_id),
        })

    protein_rows = []
    protein_written = set()

    for tx_id, exons in cds_by_tx.items():
        protein_ids = {exon.get('protein_id') for exon in exons if exon.get('protein_id')}
        if not protein_ids:
            continue
        protein_id = sorted(protein_ids)[0]
        if protein_id in protein_written:
            continue

        try:
            protein_length = get_protein_length(tx_id)
        except urllib.error.HTTPError as error:
            print(f'Warning: cannot fetch protein for {tx_id}: {error}')
            protein_length = 0

        protein_rows.append({
            'protein_id': protein_id,
            'protein_length': protein_length,
            'tx_id': tx_id,
            'gene_id': GENE_ID,
            'protein_name': protein_id,
        })
        protein_written.add(protein_id)

    print('Mapping proteins to genome...')
    protein_map_rows = []
    for tx_id, exons in cds_by_tx.items():
        if not exons:
            continue
        strand = exons[0]['strand']
        sort_reverse = strand == -1
        sorted_exons = sorted(exons, key=lambda e: e['start'], reverse=sort_reverse)

        cumulative_nt = 0
        for rank, exon in enumerate(sorted_exons, start=1):
            length = exon['end'] - exon['start'] + 1
            protein_start = cumulative_nt // 3 + 1
            protein_end = (cumulative_nt + length) // 3
            protein_map_rows.append({
                'seqnames': exon['seq_region_name'],
                'start': exon['start'],
                'end': exon['end'],
                'width': length,
                'strand': '+' if strand == 1 else '-',
                'protein_id': exon.get('protein_id', ''),
                'tx_id': tx_id,
                'exon_id': exon['id'],
                'exon_rank': rank,
                'cds_ok': length % 3 == 0,
                'protein_start': protein_start,
                'protein_end': protein_end,
            })
            cumulative_nt += length

    write_csv('transcripts.csv', transcript_rows, [
        'seqnames', 'start', 'end', 'width', 'strand', 'tx_id', 'tx_biotype',
        'tx_cds_seq_start', 'tx_cds_seq_end', 'gene_id', 'tx_name'
    ])
    write_csv('proteins.csv', protein_rows, [
        'protein_id', 'protein_length', 'tx_id', 'gene_id', 'protein_name'
    ])
    write_csv('protein_genome_map.csv', protein_map_rows, [
        'seqnames', 'start', 'end', 'width', 'strand', 'protein_id', 'tx_id',
        'exon_id', 'exon_rank', 'cds_ok', 'protein_start', 'protein_end'
    ])

    print('\n--- Summary ---')
    print('Transcripts extracted:', len(transcript_rows))
    print('Proteins extracted:', len(protein_rows))
    print('Protein to genome map rows:', len(protein_map_rows))
    print('Success! Files saved to the Gene2protein folder.')


if __name__ == '__main__':
    main()
