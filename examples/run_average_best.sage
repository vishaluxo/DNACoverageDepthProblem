# Average/Best ratio and the best code of each class (thesis Sections 4.7, 5.6)
load("load_all.sage")

# nkq=[(5,3,2),(6,2,2),(6,3,2),(6,4,2),(7,3,2),(8,3,2),(6,3,3),(5,2,5)]   # all eight classes of the thesis
nkq=[(5,3,2)]                                                                # smallest class, for a first run

for i in nkq:
    avg_best_result_generation(i[0], i[1], i[2])
