"""Combine a completed odd-order follow-up with the already completed star counts."""
import argparse
import json
from pathlib import Path
ROOT=Path(__file__).resolve().parent

def completed_row(path,n):
    data=json.loads(path.read_text())
    matches=[r for r in data['rows'] if r['n']==n]
    if len(matches)!=1 or not matches[0].get('complete'):
        raise ValueError(f'{path}: no completed n={n} row')
    return matches[0]

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('followup',type=Path)
    p.add_argument('--n',type=int,default=13)
    p.add_argument('--star-result',type=Path,default=ROOT/'data/qlc-eulerian-counts13-user-result.json')
    p.add_argument('--output',type=Path)
    args=p.parse_args()
    try:
        if args.n%2!=1:raise ValueError('This summary combines all-graph counts only at odd order.')
        full=completed_row(args.followup,args.n);star=completed_row(args.star_result,args.n)
        for field in ('eulerian_graphs','both_graphs'):
            if full[field]!=star[field]:raise ValueError(f'The runs disagree on {field}')
        if full['d_0']!=star['dstar_0']:raise ValueError('The triangle-free graph counts disagree')
        counts=full['all_graphs_totals'].copy()
        counts['star_QLCs']=star['star_sigma0_QLCs']+star['star_sigma1_on_eulerian']
        if counts['star_QLCs']>counts['QLCs']:raise ValueError('Star QLCs exceed all QLCs')
        result=dict(n=args.n,complete=True,**counts,
                    star_fraction=counts['star_QLCs']/counts['QLCs'],
                    flat_fraction_among_star=counts['flat_star_QLCs']/counts['star_QLCs'],
                    source_full=str(args.followup),source_star=str(args.star_result),
                    histogram_d=full.get('histogram_d',full.get('histogram')),histogram_dstar=star.get('histogram_dstar',star.get('histogram')),
                    flat_graphs=full.get('flat_graphs'))
        output=args.output or Path(f'paper-counts{args.n}.json')
        if output.resolve() in (args.followup.resolve(),args.star_result.resolve()):
            raise ValueError('Choose an output distinct from both input files')
        output.write_text(json.dumps(result,indent=2)+'\n')
    except (ValueError,KeyError,OSError) as error:p.error(str(error))
    print(json.dumps(result,indent=2))
    print('Saved',output)
if __name__=='__main__':main()
