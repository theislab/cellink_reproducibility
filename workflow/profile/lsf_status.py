import subprocess
import sys

jobid = sys.argv[1]
out = subprocess.run(["bjobs", "-noheader", "-o", "stat", jobid], capture_output=True, text=True).stdout.strip()
if out in ("DONE",):
    print("success")
elif out in ("EXIT", "ZOMBI"):
    print("failed")
elif out:
    print("running")
else:
    hist = subprocess.run(["bhist", "-n", "0", jobid], capture_output=True, text=True).stdout
    print("success" if "Done successfully" in hist else "failed" if "Exited" in hist else "running")
