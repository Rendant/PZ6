#include "Fourier.h"

void DFT(const std::vector<std::complex<double>>& data, std::vector<std::complex<double>>& result)
{
    const std::size_t n = data.size();

    for (std::size_t m = 0; m < n; ++m) {
        std::complex<double> sum(0.0, 0.0);
        std::size_t phase = 0;
        for (std::size_t j = 0; j < n; ++j) {
            const double angle = -2.0 * pi * phase / n;
			sum += data[j] * std::polar(1.0, angle); // std::polar тоже самое что std::complex<double>(1.0 * cos(angle), 1.0 * sin(angle))
            phase += m;
            if (phase >= n) {
                phase -= n;
            }
        }
        result[m] = sum;
    }
}
