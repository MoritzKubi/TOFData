Answer briefly:

1. What is the size of the `spectra` matrix?  
(compounds,bins) so in this case (5,200)  

2. What does `spectra[1, :]` select?  
it selects the first row of the spectra matrix.  

3. What is the difference between `.^` and `^`?  
"." applies the operation to every element of a matrix or array, without the dot we would get A^2 = A*A.  

4. What is the size of the Gaussian matrix `G`?  
(bins, comps) so in our case (200,5)  

5. What is the operator "\" doing and why can `G * A_est` be calculated?  
"\" solves linea equations and therefore solves G \ vec(totalSpec) giving us vector A_est which can then be  
applied onto G which gives us a spectrum again.  

6. How does increasing the noise affect the reconstructed spectrum?  
It makes it less accurate.

How would you filter for the peaks that are larger than the median signal?  
med = median(signal)  
large_peaks = signal[signal .> med]  

Your colleague has another mass spectrometer and "measured" (partly) different signals. 
How would you join and/or filter the dataframes to get 
* only signals at common peak positions?  
use interjoin() from DataFrames.jl  

* the highest 5 peaks of each mass spectrometer?  
we can use sort() to sort the peaks and then use first() on that and specify within first() that we want 5.  

* all signals from your mass spectrometer plus the signals from your colleagues mass spectrometer that are at other peak positions?  
use antijoin() to only get the positions fro our colleague that are different from our own.
