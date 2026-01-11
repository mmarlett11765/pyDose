import numpy as np

class SpecialModels():
    def __init__(self, isotope_halflife):
        "Initialize the SpecialModels class with isotope half-life."
        self.isotope_halflife = isotope_halflife
    
    def voiding_bladder_model(self, fraction, interval, biology_halflife):
        """
        Calculate the voiding bladder model based on given parameters.

        Parameters:
        fraction (float | Sequence of float): The fraction of the dose.
        interval (float | Sequence of float): The time interval between voids.
        biology_halflife (float | Sequence of float): The biological half-life.

        Returns:
        float: The calculated value based on the voiding bladder model.
        """

        # Convert inputs to numpy arrays for element-wise operations
        fraction = np.asarray(fraction, dtype=np.float64)
        interval = np.asarray(interval, dtype=np.float64)
        biology_halflife = np.asarray(biology_halflife, dtype=np.float64)

        # Calculate decay constants
        lambda_biology = np.log(2) / biology_halflife
        lambda_isotope = np.log(2) / self.isotope_halflife

        term1 = (1 - np.exp(-lambda_isotope * interval)) / lambda_isotope
        term2 = (1 - np.exp(-(lambda_isotope + lambda_biology) * interval)) / (lambda_isotope + lambda_biology)
        term3 = (1 / (1 - np.exp(-(lambda_isotope + lambda_biology) * interval)))

        bladder_mrt = fraction * (term1 - term2) * term3


        return bladder_mrt
