# The same statistics with exuber in Python: pip install pyexuber
import time
import numpy as np
from exuber import radf

x = np.genfromtxt("eustocks.csv", delimiter=",", skip_header=1)
t0 = time.time()
print(radf(x, lag=1))
print("Run time of the statistics: %.3f seconds" % (time.time() - t0))
