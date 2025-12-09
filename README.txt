This code is designed to drift correct data localized in ThunderSTORM with bead data also localized in ThunderSTORM. 

To use, please be sure that the filterlocs.m subfunction is in the same folder as the OneChannelDriftCorrectionforThunderSTORMtoThunderSTORM.m
Perform the drift correction with drift correction code using your  bead data and your single-molecule data.
Make sure filterlocs.m is in the same folder for this code to work. Input the xBead and yBead positions in pixels in line 46 and 47 based on their positions in the transformed csv file. Change the values in line 49 and 50 to your pixel size. Remember to change the path to of the beadfit results in lines 92 and 93 and the path of the final drift corrected csv file in line 145 to where you want them saved.