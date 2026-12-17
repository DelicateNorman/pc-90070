"""Regenerate the PC-90070 certificate, with no dependency on saved masks."""
import os, pathlib, subprocess, sys
from hashlib import sha256
import instance

root=instance.ROOT
run=instance.RUN
os.chdir(root)
os.environ.setdefault("OMP_NUM_THREADS","8")
commands=[]
def add(name,exe,*args):
    commands.append((name,[exe]+list(map(str,args))))

add("mixed","mixed")
add("seed","seed")
for r,l in enumerate("abc"):
    add(f"planes{r}","pack",r,f"bad{r}.bin",f"planes{r}.bin",64,5)
    add(f"two{r}","fiber",r,2,f"bad{r}.bin",f"two{r}.bin")
    add(f"cap{r}","sparse",2,r,f"two{r}.bin",f"cap{r}.bin")
    add(f"leftplane{r}","planes",r)
    add(f"planeHard{r}","pack",r,f"leftplane{r}.bin",f"planeHard{r}.bin",64,5)
    add(f"m4{l}","fiber",r,4,f"planeHard{r}.bin",f"m4{l}.bin")
    add(f"flats{r}","extend",2,f"planeHard{r}.bin",f"flats{r}.bin")
    add(f"flatHard{r}","pack",r,f"flats{r}.bin",f"flatHard{r}.bin",
        64 if r==1 else 84,5 if r==1 else 4)
add("small","sparse")
add("tail4b","sparse",4,1,"m4b.bin","tail4b.bin")
add("tail6b","sparse",5,1,"flatHard1.bin","tail6b.bin")
add("exactly6","sparse",6,1,"tail6b.bin","exactly6.bin")
add("need8","extend",3,"tail6b.bin","need8.bin")
for r,l in enumerate("abc"):
    add(f"one4_{r}","sparse",14,r,"tail4b.bin" if r==1 else f"m4{l}.bin","-")
add("tail6","sparse",16,1,"exactly6.bin","-")
add("tail8","sparse",18,1,"need8.bin","-")
for r,s in [(0,2),(1,0),(1,2)]:
    add(f"duo{r}{s}","intersect",r,s)

def build(exe,source=None,*args):
    subprocess.run(["g++","-std=c++20","-O3","-march=native","-fopenmp","-Wall",
                    *args,(source or exe)+".cpp","-o",str(run/exe)],check=True)

def run_stage(label,argv):
    print("+",*argv,flush=True)
    out=subprocess.check_output([str(run/argv[0]),*argv[1:]])
    (run/(label+".log")).write_bytes(out)
    print(out.decode(),end="",flush=True)
    if label in ("flatHard0","flatHard2"):
        instance.demand((run/argv[3]).stat().st_size==0,"unresolved outer flat")
    return out

def controls():
    for j,n in [(0,18),(13,19)]:
        build(f"control{j}","mixed",f"-DPLANTED={j}")
        p=subprocess.run([str(run/f"control{j}")],capture_output=True)
        instance.demand(p.returncode==23 and
            f"closed support of weight {n}".encode() in p.stderr,"planted mixed support")
        print(f"Deleted check orbit {j}: weight {n} detected",flush=True)
    build("test_pure")
    subprocess.run([str(run/"test_pure")],check=True)

def main(mode):
    instance.main()
    if mode=="input":return
    if mode=="controls":
        controls()
        return
    if mode=="full":
        controls()
    for exe in sorted(set(cmd[0] for label,cmd in commands)):
        if mode=="full" or (mode=="mixed")== (exe=="mixed"):
            build(exe)
    transcript=b""
    for label,cmd in commands:
        if mode=="full" or (mode=="mixed")== (label=="mixed"):
            transcript+=run_stage(label,cmd)
    if mode=="full":
        expected=(root/"check_output.txt").read_bytes()
        instance.demand(transcript==expected,"stage output mismatch")
        print("Verified all stages",sha256(transcript).hexdigest())
    elif mode=="mixed":
        print("Mixed check only; this requires the pure factor exclusion.")
    else:
        print("Factor check only; no mixed check in this mode.")

if __name__=="__main__":
    if len(sys.argv)!=2 or sys.argv[1] not in ("input","mixed","pure","controls","full"):
        raise SystemExit("usage: python3 -B verify.py input|mixed|pure|controls|full")
    main(sys.argv[1])
