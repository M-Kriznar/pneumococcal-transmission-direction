#! /usr/bin/env python

#	run get_positions.py on all ws in wslist and all snps in snpslist
import subprocess

#	change the list as necessary
wslist = ["50","100", "150", "200", "250", "300", "350", "400", "450", "500", "550", "600", "650", "700", "750", "800", "850", "900", "950", "1000"]
snpslist = ["1","2","3","4","5","6","7","8","9", "10", "15", "20","25", "30", "35", "40", "45", "50"]


for arg1 in wslist:
	for arg2 in snpslist:
		subprocess.run(["python", "get_positions.py", arg1, arg2])
		
#	move all outputs into a new directory
import os
import shutil
import glob

src_dir = os.getcwd()  # current directory
dst_dir = os.path.join(src_dir, 'output_loop_get_positions')

if not os.path.exists(dst_dir):
    os.mkdir(dst_dir)
       
for file in glob.glob(os.path.join(src_dir, 'Positions_file*')):
    filename = os.path.basename(file)
    dst_file = os.path.join(dst_dir, filename)
    if os.path.isfile(dst_file):
        os.remove(dst_file)
    shutil.move(file, dst_dir)
    print(f"{file} moved and replaced to {dst_dir}")
    
    
#	return number of windows for each of the ws and snps combinations

#import os
path = './output_loop_get_positions'

for textfilename in os.listdir(path):
    full_path = os.path.join(path, textfilename)
    if os.path.isfile(full_path):
        with open(full_path) as file:
            contents = file.read()
            num_commas = contents.count(",")
            if num_commas > 0:
            	num_commas = num_commas + 1
            	total_windows = num_commas / 2
            	print("Number of commas in {}: {}".format(textfilename, total_windows))
            	
            	
            	
            	