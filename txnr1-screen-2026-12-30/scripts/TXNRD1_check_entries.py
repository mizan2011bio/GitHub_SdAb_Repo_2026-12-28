import requests
H = {'User-Agent': 'TXNRD1-Sec498-check/1.0'}
for pid in ['2J3N', '1H6V']:
    r = requests.get(f'https://data.rcsb.org/rest/v1/core/entry/{pid}', timeout=60, headers=H)
    j = r.json()
    print(pid, '| title:', (j.get('struct') or {}).get('title'))
    print('  resolution:', j.get('rcsb_entry_info', {}).get('resolution_combined'))
    for k in ['rcsb_entity_source_organism']:
        if k in j and j[k]:
            print(' ', k, j[k])
    for e in j.get('polymer_entities', [])[:2]:
        seq = e.get('entity_poly', {}).get('pdbx_seq_one_letter_code_can', '')
        print('  seq len', len(seq), '| tail:', seq[-25:] if seq else 'n/a')
