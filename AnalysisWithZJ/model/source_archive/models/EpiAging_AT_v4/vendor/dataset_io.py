"""Logical per-gene interface for the compact V3 dataset; no scaling applied."""
import torch
import numpy as np

class EpiAgingDataset(torch.utils.data.Dataset):
    def __init__(self,path):
        self.data=torch.load(path,map_location='cpu',weights_only=True)
        assert self.data['format_version']==3
    def __len__(self):return len(self.data['gene_ids'])
    def __getitem__(self,i):
        d=self.data
        result={'gene_id':d['gene_ids'][i],'tissue':d['tissue'],'celltype':d['celltype'],
          'label':int(d['labels'][i]),'label_name':d['label_names'][i],'modalities':{}}
        for mark in d['marks']:
            m=d['modalities'][mark];a,b=map(int,m['offsets'][i:i+2])
            result['modalities'][mark]={'tokens':m['tokens'][a:b],
              'valid_mask':m['valid_mask'][a:b],'modality_present':bool(m['modality_present'][i])}
        return result

RF_FIELDS=['m3_mean','m3_std','m3_max','m27_mean','m27_std','m27_max',
 'dist_to_tss_kb_mean','dist_to_tss_kb_std','rel_gene_start_mean','rel_gene_start_std',
 'overlap_gene_mean','n_valid_bins']

def rf_features(data):
    """Summarize precisely the stored valid tokens; population std (ddof=0)."""
    blocks=[]
    for mark in data['marks']:
        m=data['modalities'][mark];x=m['tokens'].numpy().astype(np.float64)
        valid=m['valid_mask'].numpy();offsets=m['offsets'].numpy()[:-1]
        count=np.add.reduceat(valid.astype(np.int64),offsets)
        denom=np.maximum(count,1)[:,None]
        masked=np.where(valid[:,None],x,0)
        mean=np.add.reduceat(masked,offsets,axis=0)/denom
        variance=np.maximum(0,np.add.reduceat(masked**2,offsets,axis=0)/denom-mean**2)
        std=np.sqrt(variance)
        max_signal=np.maximum.reduceat(np.where(valid[:,None],x[:,:2],-np.inf),offsets,axis=0)
        block=np.column_stack([mean[:,0],std[:,0],max_signal[:,0],mean[:,1],std[:,1],max_signal[:,1],
          mean[:,2],std[:,2],mean[:,3],std[:,3],mean[:,4],count])
        block[count==0]=0
        assert np.isfinite(block).all()
        blocks.append(block.astype(np.float32))
    return np.concatenate(blocks,axis=1),[m+'__'+f for m in data['marks'] for f in RF_FIELDS]
