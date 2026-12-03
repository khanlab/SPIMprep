"""log network/disk/cpu every 5 s"""
import time,sys
def snap():
    rx=int(open('/sys/class/net/bond-UWO/statistics/rx_bytes').read())
    d=[l.split() for l in open('/proc/diskstats') if ' md0 ' in l][0]
    c=list(map(int,open('/proc/stat').readline().split()[1:]))
    m=int(open('/sys/fs/cgroup/system.slice/rri-cbs-h7.schulich.uwo.ca_slurmstepd.scope/job_320418/memory.current').read())
    return time.time(),rx,int(d[5])*512,int(d[9])*512,sum(c),c[3]+c[4],c[4],m
a=snap()
while True:
    time.sleep(5); b=snap(); dt=b[0]-a[0]; tot=(b[4]-a[4]) or 1
    print(f"{time.strftime('%T')} net_in={(b[1]-a[1])/dt/1e9:.2f}GB/s disk_rd={(b[2]-a[2])/dt/1e9:.2f} disk_wr={(b[3]-a[3])/dt/1e9:.2f} busy_cores={128*(1-(b[5]-a[5])/tot):.0f} iowait={128*(b[6]-a[6])/tot:.0f} mem={b[7]/1e9:.0f}GB",flush=True); a=b
