import fsspec,h5py,json
url='https://cellgeni.cog.sanger.ac.uk/hormonecellatlas/download/Pituitary_annotated.h5ad'
with fsspec.open(url,'rb',block_size=65536,cache_type='blockcache') as stream:
    with h5py.File(stream,'r') as f:
        print('ROOT',list(f),flush=True)
        print('X',dict(f['X'].attrs),flush=True)
        print('OBS',list(f['obs']),flush=True)
        print('VAR',list(f['var']),flush=True)
        if 'raw' in f:
            print('RAW',list(f['raw']),flush=True)
            if 'X' in f['raw']:print('RAWX',dict(f['raw/X'].attrs),flush=True)
        def show(name,item):
            if isinstance(item,h5py.Dataset):print(name,item.shape,str(item.dtype),flush=True)
        for key in ['obs','var']:f[key].visititems(show)
