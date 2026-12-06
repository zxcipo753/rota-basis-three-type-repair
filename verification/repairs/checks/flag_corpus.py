"""Replay all archived starts, including an independent adjacent-path classification."""
import gzip
import json
from collections import Counter
from pathlib import Path
from flag_repair import excess, profiles
from replay import binary_rank, graphic_rank, old_blockages, verify

DATA=Path(__file__).resolve().parent/"data"


def adjacent_works(start,vectors,rank):
    n=len(start); ds=profiles(start); beta,K=excess(ds)
    def nullity(columns):
        return sum(n-rank([vectors[r][level] for r,level in enumerate(c)],n) for c in columns)
    for level in K:
        dst=next(j for j in range(n) if ds[j][level]<0)
        arcs=[[] for _ in start]
        for r,row in enumerate(zip(*start)):
            i,j=row.index(level),row.index(level+1)
            arcs[i].append((r,i,j))
        todo=[(beta,[],{beta})]
        while todo:
            i,path,seen=todo.pop()
            if i==dst:
                cols=[col[:] for col in start]
                for r,u,v in reversed(path):
                    cols[u][r],cols[v][r]=cols[v][r],cols[u][r]
                    if nullity(cols)>1:break
                else:
                    if nullity(cols)==0 or len(excess(profiles(cols))[1])<len(K):
                        return True
                continue
            for edge in arcs[i]:
                j=edge[2]
                if j not in seen:todo.append((j,path+[edge],seen|{j}))
    return False


def check():
    reference=json.loads((DATA/"verification.json").read_text())
    groups=json.loads(gzip.decompress((DATA/"flag_samples.json.gz").read_bytes()))
    assert len(groups)==len(reference["sample_groups"])
    sizes=Counter();lengths=Counter();total=sub=blocked=selected=0
    for entry,metadata in zip(groups,reference["sample_groups"]):
        vectors=entry["vectors"]
        rank={"graphic_rank":graphic_rank,"binary_rank":binary_rank}[entry["oracle"]]
        assert len(entry["starts"])==metadata["states"]
        assert all([x.bit_length() for x in row]==list(range(1,len(row)+1)) for row in vectors)
        missed=0
        for array in entry["starts"]:
            steps=verify(array,vectors,rank);lengths[len(steps)]+=1;total+=len(steps)
            if not adjacent_works(array,vectors,rank):
                missed+=1
                if metadata["in_fffail"]:
                    selected+=1;sub+=len(steps)
                    hist,_=old_blockages(array,vectors,rank);sizes.update(hist)
        assert missed==metadata["old_blocked"];blocked+=missed
    assert dict(lengths)=={int(k):v for k,v in reference["all"]["swaps_to_zero"].items()}
    assert dict(sizes)=={int(k):v for k,v in reference["old_path_min_new_circuit_size"].items()}
    assert (sum(lengths.values()),total,blocked,selected,sub)==(920,2187,252,192,359)
    return dict(starts=sum(lengths.values()),swaps=total,old_blocked=blocked,selected=selected,
                selected_swaps=sub,old_path_circuits=sizes)


if __name__=="__main__":
    print(json.dumps(check(),indent=2))

