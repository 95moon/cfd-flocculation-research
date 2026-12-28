from PIL import Image
from pathlib import Path
D=Path(__file__).resolve().parent
frames=sorted((D/'frames').glob('*.png'))
assert len(frames)==len((D/'bulk.csv').read_text().splitlines())-1
seq=[Image.open(p).convert('RGB').resize((602,504),Image.Resampling.LANCZOS).quantize(192) for p in frames]
seq[0].save(D/'flow.gif',save_all=True,append_images=seq[1:],duration=100,loop=0,disposal=2)
assert Image.open(D/'flow.gif').n_frames==len(frames)
print(len(frames))
