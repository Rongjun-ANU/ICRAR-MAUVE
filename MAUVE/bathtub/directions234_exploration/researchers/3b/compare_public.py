"""Optional online cross-check of the six published arXiv panel vertices. Run after paper1.py."""
from hashlib import sha256
from urllib.request import urlopen
from paper1 import HERE, vector, pd, np

url = 'https://arxiv.org/pdf/2605.31412'
with urlopen(url,timeout=25) as handle:
    pdf = handle.read()
public = vector(pdf,10)
local = pd.read_csv(HERE/'figure5.csv').query("sample == 'manuscript_zip'")[['x','rho']].to_numpy()
assert np.max(np.abs(public-local))<2e-6
out = pd.DataFrame(public,columns=['x','rho'])
out['dx'],out['drho']=(public-local).T
out['url'],out['sha256']=url,sha256(pdf).hexdigest()
out.to_csv(HERE/'public_arxiv.csv',index=False)
print('Maximum discrepancy',np.max(np.abs(public-local)))
