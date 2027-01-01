#!/bin/python3


#structure -K 2 -o k2run1.txt;


K_value = int(input('Enter number of maximum clusters: '))
R_value = int(input('Enter number of replicates: '))



for i in range(2, K_value+1):
    Line = ""
    for j in range(1, R_value + 1):
        Line += f"structure -K {i} -o k{i}run{j}.txt; "
        
    print(Line)

         
     