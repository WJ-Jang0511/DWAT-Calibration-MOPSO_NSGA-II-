#Catchment Assessment Tool by KICT from 2008
Version = 2.0.0.1

Title = 
StartTime = 1991, 01, 01, 00, 00
EndTime = 2022, 12, 31, 00, 00
Parameter = 86400, 10
NodeCount = 6

Node = Climate
NodeID = 17
Name = 248_Jangsu
Rainfall = DWAT_Climate/248_Jangsu.dat
Evaporation = 
Adjustment = 1.000000, 0.000000
Calculation = 1, 35.66, 406.87, 10
Position = 639.301, 102.218
EndNode

Node = Urban
NodeID = 19
Name = 300101A
Desc = 
Topology = 1.00842e+08, 0.24, 0.04, 0.96, 0.73, 2, 5
Soil = 0.25, 580, 0.56, 0.032677, 0.106729, 0.240455, 0.00079, 0.0099, 7
Infiltro = 0, 7.53165, 0.00263889, 0.0224444, 0.00115
River = 578687, 577687, 1990, 0.002, 515000, 0.099, 579687, 530954, 0
Intake = 0, , -1, -1, 0, 0
GWout = 0, 0, 0.05, 1000, 3000, 5e-07
Evaporation = 10000, 2, 0.3, 0.4, 0.5, 0.6, 0.7, 0.7, 0.8, 0.8, 0.7, 0.6, 0.4, 0.3
Weather = 1, 17:100;100
Snow = 0, 0.5, 0.05, 0.1, 0, 0, 0
Position = 659.303, 118.656
EndNode

Node = Import
NodeID = 20
Name = 300101A_Import
Desc = 
Type = 1
Constant = 10000.00
Series = Import/Run1_300101A_Sewage.dat
Table = 0, 0
Leakage = 0
Position = 657.768, 82.4476
EndNode

Node = Junction
NodeID = 24
Name = Cal_Run1_J
Desc = 
Position = 700.873, 122.124
EndNode

Node = Link
NodeID = 25
Name = Link 1
Desc = 
Method = 0
Muskingum = 1, 0.25, 1.5
Cunge = 2.72644e-40, 0, 0.03, 3.68935e+19, 0
Kinematic = 1.87713e-09, 0.005, 1000, 10, 15, 5, 0.1
Connect = 19, 24
EndNode

Node = Link
NodeID = 26
Name = Link 2
Desc = 
Method = 0
Muskingum = 1, 0.25, 1.5
Cunge = 2.72644e-40, 0, 0.03, 3.68935e+19, 0
Kinematic = 1.87713e-09, 0.005, 1000, 10, 15, 5, 0.1
Connect = 20, 24
EndNode

