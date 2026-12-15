#!/usr/bin/env python3
"""Retrospective gene-level QC; Python standard library only."""
import argparse
import csv
import json
import sys
from collections import defaultdict, Counter
from pathlib import Path
from bisect import bisect_right
from urllib.parse import unquote

SOURCES = ('Augustus', 'HiQ', 'GeneMark', 'pasa')
BIN = 100000
CATEGORIES = ('Consistent_Full','Consistent_Partial','Consistent_Fragment',
              'Inconsistent_Full','Inconsistent_Partial','Inconsistent_Fragment',
              'Contamination_Full','Contamination_Partial','Contamination_Fragment','Unknown')


def log(s):
    print(s, flush=True)


def merge(parts):
    out = []
    for a,b in sorted(parts):
        if out and a <= out[-1][1]:
            out[-1] = (out[-1][0], max(out[-1][1], b))
        else:
            out.append((a,b))
    return out


def length(parts):
    return sum(b-a for a,b in parts)


def overlap(a,b):
    i=j=n=0
    while i<len(a) and j<len(b):
        x,y=a[i]; u,v=b[j]
        n += max(0,min(y,v)-max(x,u))
        if y<=v: i+=1
        else: j+=1
    return n


def junctions(parts):
    return {(x[1],y[0]) for x,y in zip(parts,parts[1:]) if x[1]<y[0]}


def attrs(s):
    return {k:unquote(v) for field in s.strip().split(';') if '=' in field
            for k,v in [field.split('=',1)]}


def gff(path):
    with path.open() as f:
        for lineno,line in enumerate(f,1):
            if line.startswith('##FASTA'): break
            if not line.strip() or line.startswith('#'): continue
            a=line.rstrip('\n\r').split('\t')
            if len(a)!=9: raise ValueError(f'{path}:{lineno}: expected 9 tab-separated columns')
            yield a


class Model:
    __slots__=('key','parts','n','j','lo','hi','score')

    def __init__(self,key,parts,score=None):
        self.key=key
        self.parts=merge(parts)
        self.n=length(self.parts)
        self.j=junctions(self.parts)
        self.lo=self.parts[0][0]; self.hi=self.parts[-1][1]
        self.score=score


class Index:

    def __init__(self, models):
        self.bins=defaultdict(list)
        for m in models:
            chrom,strand=m.key[:2]
            for b in range(m.lo//BIN,(m.hi-1)//BIN+1):
                self.bins[chrom,strand,b].append(m)

    def query(self,m):
        seen=set()
        chrom,strand=m.key[:2]
        for b in range(m.lo//BIN,(m.hi-1)//BIN+1):
            for x in self.bins.get((chrom,strand,b),()):
                if x not in seen and x.lo<m.hi and x.hi>m.lo:
                    seen.add(x)
                    yield x


def read_models(path, final=False):
    groups=defaultdict(list); parents={}; types=Counter()

    for a in gff(path):
        chrom,src,typ,start,end,score,strand,phase,attr=a

        if typ not in ('CDS','mRNA','transcript'): continue

        d=attrs(attr)

        if typ in ('mRNA','transcript'):
            if final and 'ID' in d: parents[d['ID']]=d.get('Parent','')
            continue

        if not d.get('Parent'):
            raise ValueError(f'CDS missing Parent in {path}: {attr}')

        if strand not in ('+','-'):
            raise ValueError(f'Unexpected CDS strand {strand}')

        for pid in d['Parent'].split(','):
            groups[chrom,strand,src,pid].append((int(start)-1,int(end)))

    models=[Model(k,v) for k,v in groups.items()]
    types.update(m.key[2] for m in models)

    log(f'{path.name}: {len(models)} CDS models; {dict(types)}')

    return models,parents


def read_alignments(path,feature):
    groups=defaultdict(list); scores={}; missing=0; inconsistent_scores=0

    for a in gff(path):
        chrom,src,typ,start,end,score,strand,attrphase,attr=a

        if typ!=feature: continue
        if strand not in ('+','-'): continue

        d=attrs(attr)

        if not d.get('ID'):
            raise ValueError(f'Missing alignment ID: {attr}')

        # Target name disambiguates repeated IDs attached to different queries.
        key=(chrom,strand,src,d['ID'],d.get('Target','').split(' ')[0])
        groups[key].append((int(start)-1,int(end)))

        try:
            val=float(score)
        except ValueError:
            val=None; missing+=1

        if key in scores and scores[key]!=val:
            inconsistent_scores+=1
            old=scores[key]
            scores[key]=min(old,val) if old is not None and val is not None else None
        else:
            scores[key]=val

    models=[Model(k,v,scores[k]) for k,v in groups.items()]

    log(f'{path.name}: {len(models)} alignment groups; {missing} segments without numeric score; {inconsistent_scores} score disagreements')

    if not models:
        raise ValueError(f'No {feature} features in {path}')

    return Index(models)


def fasta(path):
    name=None; seq=[]

    with path.open() as f:
        for line in f:
            if line.startswith('>'):
                if name is not None:
                    yield name,''.join(seq).upper()

                name=line[1:].split()[0]; seq=[]

            elif line.strip():
                seq.append(line.strip())

    if name is not None:
        yield name,''.join(seq).upper()


def unique_fasta(path, transform):
    d={}

    for k,s in fasta(path):
        if k in d:
            raise ValueError(f'Duplicate FASTA ID {k} in {path}')

        d[k]=transform(s)

    return d


def read_omark(path):
    d={}; cat=None

    with path.open() as f:
        for line in f:
            s=line.strip()

            if not s: continue

            if s.startswith('>'):
                cat=s[1:]

                if cat not in CATEGORIES:
                    raise ValueError(f'Unexpected OMArk category: {cat}')

            else:
                if cat is None or s in d:
                    raise ValueError(f'Invalid/duplicate OMArk ID: {s}')

                d[s]=cat

    return d


def read_busco(path,ids):
    result=defaultdict(set)

    with path.open() as f:
        for line in f:
            if line.startswith('#') or not line.strip(): continue

            a=line.split()

            if len(a)>=3 and a[2] in ids:
                result[a[2]].add((a[0],a[1]))

    return result


def repeat_index(path):
    g=defaultdict(list)

    with path.open() as f:
        for line in f:
            if not line.strip() or line.startswith(('#','track','browser')): continue

            a=line.split(); chrom=a[0]; s,e=map(int,a[1:3])

            if s<0 or e<=s:
                raise ValueError(f'Invalid BED interval: {line}')

            g[chrom].append((s,e))

    out={}

    for k,v in g.items():
        p=merge(v); out[k]=(p,[b for a,b in p])

    return out


def repeat_overlap(m,index):
    p,ends=index.get(m.key[0],([],[])); n=0

    for a,b in m.parts:
        i=bisect_right(ends,a)

        while i<len(p) and p[i][0]<b:
            x,y=p[i]; n+=max(0,min(b,y)-max(a,x)); i+=1

    return n/m.n


def junction_f1(a,b):
    if not a and not b:
        return 1.0

    return 2*len(a & b)/(len(a)+len(b))


def predictor_support(m,index):
    out={s:{'any':0,'loose':0,'strong':0,'exact':0,'best':None} for s in SOURCES}

    for x in index.query(m):
        s=x.key[2]

        if s not in out:
            raise ValueError(f'Unexpected predictor {s}')

        ov=overlap(m.parts,x.parts)

        if not ov: continue

        a=ov/m.n; b=ov/x.n; j=junction_f1(m.j,x.j)
        r=out[s]; r['any']=1

        r['loose']|=int(min(a,b)>=.50 and j>=.50)
        r['strong']|=int(min(a,b)>=.80 and j>=.80)
        r['exact']|=int(m.parts==x.parts)

        # Keep overlap and junction metrics from the SAME candidate.
        rank=(min(a,b)*j,min(a,b),j,a,b,x.key[3])

        if r['best'] is None or rank>r['best']:
            r['best']=rank

    return out


def intersect_parts(a,b):
    i=j=0; out=[]

    while i<len(a) and j<len(b):
        x,y=a[i]; u,v=b[j]
        lo,hi=max(x,u),min(y,v)

        if lo<hi:
            out.append((lo,hi))

        if y<=v: i+=1
        else: j+=1

    return out


def evidence(m,index,high=None):
    covered=[]; best=0; js=set()
    high_cov=[]; high_best=0; high_js=set(); best_score=None

    for x in index.query(m):
        parts=intersect_parts(m.parts,x.parts)

        if not parts: continue

        n=length(parts); covered.extend(parts); js.update(m.j & x.j)

        if n>best or (n==best and x.score is not None and (best_score is None or x.score>best_score)):
            best=n; best_score=x.score

        if high is not None and x.score is not None and x.score>=high:
            high_cov.extend(parts)
            high_best=max(high_best,n)
            high_js.update(m.j & x.j)

    def jr(j):
        return len(j)/len(m.j) if m.j else None

    out={'union':length(merge(covered))/m.n,
         'best':best/m.n,
         'junction':jr(js),
         'best_score':best_score}

    if high is not None:
        out.update(high_union=length(merge(high_cov))/m.n,
                   high_best=high_best/m.n,
                   high_junction=jr(high_js))

    return out


def pct(n):
    return '' if n is None else round(100*n,3)


def write_table(path,rows):
    if not rows:
        raise ValueError(f'No rows for {path}')

    with path.open('w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]),delimiter='\t',lineterminator='\n')
        w.writeheader()
        w.writerows(rows)


def summarize(rows,keys):
    groups=defaultdict(list)

    for r in rows:
        groups[tuple(r[k] for k in keys)].append(r)

    out=[]

    for label,rr in sorted(groups.items(),key=lambda item:(-len(item[1]),str(item[0]))):
        n=len(rr); counts=Counter(r['omark_category'] for r in rr)
        res=dict(zip(keys,label)); res['n']=n

        for c in CATEGORIES:
            res[c+'_n']=counts[c]
            res[c+'_pct']=pct(counts[c]/n)

        for k,fn in {
            'fragmented':lambda r:r['omark_category'].endswith('_Fragment'),
            'partial':lambda r:r['omark_category'].endswith('_Partial'),
            'inconsistent':lambda r:r['omark_category'].startswith('Inconsistent'),
            'not_full_consistent':lambda r:r['omark_category']!='Consistent_Full',
            'short_lt200':lambda r:r['protein_length_aa']<200,
            'single_exon':lambda r:r['cds_exon_count']==1,
            'rna_low_union_lt20':lambda r:r['rna_union_pct']<20,
            'protein_low_union_lt20':lambda r:r['protein_union_pct']<20,
            'protein_highscore_low_union_lt20':lambda r:r['protein_score80_union_pct']<20,
            'repeat_ge50':lambda r:r['repeat_cds_pct']>=50,
            'busco_assigned':lambda r:bool(r['busco_ids']),
            'busco_complete':lambda r:bool({'Single','Duplicated'} & set(r['busco_status'].split(';'))),
            'cds_terminal_codons_present':lambda r:r['cds_terminal_codons']=='both',
        }.items():

            v=sum(fn(r) for r in rr)
            res[k+'_n']=v
            res[k+'_pct']=pct(v/n)

        for k in ('rna_union_pct','rna_best_pct','protein_union_pct','protein_best_pct',
                  'protein_score80_union_pct','repeat_cds_pct','protein_length_aa'):

            res['mean_'+k]=round(sum(r[k] for r in rr)/n,3)

        out.append(res)

    return out


def main():

    ap=argparse.ArgumentParser(description=__doc__)

    ap.add_argument('--annotation',type=Path,required=True,help='funannotate_v2 or archived annotation directory')
    ap.add_argument('--qc',type=Path,required=True,help='matching annotation_qc/funannotate_v2 directory')
    ap.add_argument('--out',type=Path,required=True)
    ap.add_argument('--expected-proteins',type=int,default=29623)

    args=ap.parse_args()

    misc=args.annotation/'predict_misc'
    res=args.annotation/'predict_results'

    pfx='Gloydius_ussuriensis_AMNH_21010'
    tag='Gloydius_ussuriensis_funannotate_v2'

    paths={
        'final_gff':res/(pfx+'.gff3'),
        'proteins':res/(pfx+'.proteins.fa'),
        'cds':res/(pfx+'.cds-transcripts.fa'),
        'predictions':misc/'gene_predictions.gff3',
        'rna':misc/'transcript_alignments.gff3',
        'protein_evidence':misc/'protein_alignments.gff3',
        'repeats':misc/'repeatmasker.bed',
        'omark':args.qc/'omark'/tag/(tag+'.ump'),
        'busco':args.qc/'compleasm'/tag/'full_table.tsv'
    }


    # check input files

    for k,p in paths.items():
        if not p.is_file() or p.stat().st_size==0:
            raise FileNotFoundError(f'{k}: {p}')

    args.out.mkdir(parents=True,exist_ok=True)

    if (args.out/'.completed').exists():
        raise FileExistsError('Output already marked completed; use another directory')


    # load final gene models and protein sequences

    final,parents=read_models(paths['final_gff'],True)

    proteins=unique_fasta(paths['proteins'],lambda s:len(s.rstrip('*')))


    # assess CDS terminal codons

    def codons(s):
        a=s.startswith('ATG')
        b=s[-3:] in ('TAA','TAG','TGA')

        return ('both' if a and b else 'start_only' if a else 'stop_only' if b else 'neither',len(s)%3)

    cds=unique_fasta(paths['cds'],codons)


    # load OMArk classifications

    omark=read_omark(paths['omark'])
    ids={m.key[3] for m in final}


    # verify consistency among input files

    if len(final)!=len(ids) or len(ids)!=args.expected_proteins:
        raise ValueError(f'Unexpected final models: {len(final)}, unique IDs: {len(ids)}')

    for label,d in [('proteins',proteins),('CDS FASTA',cds),('OMArk',omark)]:

        if set(d)!=ids:
            raise ValueError(f'{label} ID mismatch; missing {len(ids-set(d))}, extra {len(set(d)-ids)}; missing examples {list(sorted(ids-set(d)))[:5]}')

    if ids-set(parents):
        raise ValueError('Missing transcript-to-gene links in GFF3')

    if len({parents[i] for i in ids})!=len(ids):
        raise ValueError('Expected one transcript per gene')


    # load Compleasm assignments

    busco=read_busco(paths['busco'],ids)

    if not busco:
        raise ValueError('No BUSCO assignments matched final IDs')

    log(f'OMArk counts: {dict(Counter(omark.values()))}; BUSCO-assigned proteins: {len(busco)}')


    # load predictor models

    predictors,_=read_models(paths['predictions'])
    index=Index(predictors)

    if set(m.key[2] for m in predictors)!=set(SOURCES):
        raise ValueError('Unexpected predictor source set')


    # load transcript, protein and repeat evidence

    rna=read_alignments(paths['rna'],'cDNA_match')
    prot=read_alignments(paths['protein_evidence'],'nucleotide_to_protein_match')
    repeat=repeat_index(paths['repeats'])

    if not set(repeat)&{m.key[0] for m in final}:
        raise ValueError('Repeat and GFF chromosomes do not match')


    # perform gene-level quality assessment

    rows=[]

    for i,m in enumerate(sorted(final,key=lambda x:(x.key[0],x.lo,x.key[3])),1):

        chrom,strand,src,pid=m.key

        p=predictor_support(m,index)
        r=evidence(m,rna)
        e=evidence(m,prot,80)

        assignments=busco.get(pid,set())
        cat=omark[pid]

        d={
            'gene_id':parents[pid],
            'protein_id':pid,
            'chromosome':chrom,
            'start_1based':m.lo+1,
            'end_1based':m.hi,
            'strand':strand,
            'protein_length_aa':proteins[pid],
            'cds_bp':m.n,
            'cds_exon_count':len(m.parts),
            'cds_terminal_codons':cds[pid][0],
            'cds_fasta_length_mod3':cds[pid][1],
            'omark_category':cat,
            'busco_ids':';'.join(sorted({x[0] for x in assignments})),
            'busco_status':';'.join(sorted({x[1] for x in assignments})),
            'busco_id_status':';'.join(f'{a}:{b}' for a,b in sorted(assignments)),
            'repeat_cds_pct':pct(repeat_overlap(m,repeat)),
            'rna_union_pct':pct(r['union']),
            'rna_best_pct':pct(r['best']),
            'rna_junction_pct':pct(r['junction']),
            'protein_union_pct':pct(e['union']),
            'protein_best_pct':pct(e['best']),
            'protein_junction_pct':pct(e['junction']),
            'protein_best_overlap_gff_score':e['best_score'] if e['best_score'] is not None else '',
            'protein_score80_union_pct':pct(e['high_union']),
            'protein_score80_best_pct':pct(e['high_best']),
            'protein_score80_junction_pct':pct(e['high_junction'])
        }


        # collapse AUGUSTUS and HiQ into one biological predictor family
        # for exclusive and combined predictor support

        for kind in ('any','loose','strong','exact'):

            sources=[s for s in SOURCES if p[s][kind]]

            families=[name for name, members in [('Augustus',('Augustus','HiQ')),
                                                 ('GeneMark',('GeneMark',)),
                                                 ('PASA',('pasa',))]
                      if any(s in sources for s in members)]

            d[kind+'_sources']='+'.join(sources) or 'None'
            d[kind+'_families']='+'.join(families) or 'None'
            d[kind+'_family_n']=len(families)


        # retain individual predictor support statistics

        for s in SOURCES:

            for kind in ('any','loose','strong','exact'):
                d[s+'_'+kind]=p[s][kind]

            best=p[s]['best']

            for k,v in [('best_final_cds_pct',best[3] if best else 0),
                        ('best_predictor_cds_pct',best[4] if best else 0),
                        ('best_junction_f1_pct',best[2] if best else None)]:

                d[s+'_'+k]=pct(v)

            d[s+'_best_model_id']=best[5] if best else ''


        # classify proteins by length and coding exon count

        d['length_class']='lt100' if proteins[pid]<100 else '100_199' if proteins[pid]<200 else 'ge200'
        d['exon_class']='single' if len(m.parts)==1 else 'multi'


        # candidates for manual inspection only; not a deletion rule

        d['review_priority']=int(cat=='Unknown' and d['rna_union_pct']<20 and d['protein_union_pct']<20)

        rows.append(d)

        if i%5000==0:
            log(f'Processed {i}/{len(final)} genes')


    # write comprehensive gene-level QC table

    write_table(args.out/'gene_level_qc.tsv',rows)


    # generate summary tables

    for fname,keys in [
        ('by_strong_predictor',['strong_families']),
        ('by_loose_predictor',['loose_families']),
        ('by_exact_predictor',['exact_families']),
        ('by_omark_category',['omark_category']),
        ('by_predictor_and_structure',['strong_families','length_class','exon_class'])
    ]:

        write_table(args.out/(fname+'.tsv'),summarize(rows,keys))


    # summarize individual predictors

    by_source=[]

    for s in SOURCES:

        subset=[dict(r,predictor=s) for r in rows if r[s+'_strong']]

        if subset:
            by_source.extend(summarize(subset,['predictor']))

    if by_source:
        write_table(args.out/'by_individual_predictor.tsv',by_source)


    # generate compact summary table

    fields=['strong_families',
            'n',
            'Consistent_Full_pct',
            'Unknown_pct',
            'fragmented_pct',
            'partial_pct',
            'inconsistent_pct',
            'short_lt200_pct',
            'single_exon_pct',
            'rna_low_union_lt20_pct',
            'protein_low_union_lt20_pct',
            'repeat_ge50_pct']

    compact=[{k:r[k] for k in fields} for r in summarize(rows,['strong_families'])]

    write_table(args.out/'predictor_summary_compact.tsv',compact)

    for row in compact:
        log('\t'.join(str(row[k]) for k in fields))


    # save run metadata

    meta={
        'inputs':{
            k:{
                'path':str(v),
                'size_bytes':v.stat().st_size,
                'mtime':v.stat().st_mtime
            } for k,v in paths.items()
        },
        'proteins':len(rows),
        'omark_counts':dict(Counter(omark.values())),
        'strong_rule':'same strand; reciprocal CDS coverage >=80%; exact coding junction F1 >=80%',
        'loose_rule':'same strand; reciprocal CDS coverage >=50%; exact coding junction F1 >=50%',
        'notes':[
            'CDS intervals converted from GFF3 to zero-based half-open; repeats assumed BED coordinates',
            'Augustus and HiQ merged only for predictor-family combinations',
            'Union coverage is across all matching alignment groups; best is maximum individual alignment CDS coverage',
            'GFF score >=80 is descriptive, NOT a recreation of Exonerate --percent 80',
            'Alignment groups assumed unique per chromosome/strand/source/ID/target; junctions inferred from adjacent aligned segments',
            'CDS terminal codons are a sequence proxy, not Funannotate partial flags',
            'No model is deleted; support is geometric concordance, not EVM provenance',
            'RNA transcript evidence is not independent of PASA; no read-level BAM junction validation performed'
        ]
    }

    (args.out/'run_metadata.json').write_text(json.dumps(meta,indent=2)+'\n')

    (args.out/'.completed').touch()

    log(f'Completed: {args.out}')


if __name__=='__main__':
    main()