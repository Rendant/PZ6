#include "Fourier.h"

#include <utility>

void FFT(const std::vector<std::complex<double>>& data, std::vector<std::complex<double>>& result)
{
    const std::size_t n = data.size();

    result = data;

    // изменяем порядок элементов в массиве с помощью побитовой перестановки
    std::size_t reversed = 0;

    for (std::size_t i = 1; i < n; ++i) {
        std::size_t bit = n >> 1;

        while (reversed & bit) {
            reversed ^= bit;
            bit >>= 1;
        }

        reversed |= bit;

        if (i < reversed) {
            std::swap(result[i], result[reversed]);
        }
    }

    // объединение ДПФ
    for (std::size_t half = 1; half < n; half *= 2) {
        const std::size_t block = 2 * half; // сколько элементов в блоке
        const double angleStep = -2.0 * pi / block;
        for (std::size_t offset = 0; offset < half; ++offset) {
			const std::complex<double> factor = std::polar(1.0, angleStep * offset); // поворачивающий множитель, для каждого сдвига считается один раз
            for (std::size_t i = offset; i < n; i += block) {
                const std::complex<double> left = result[i]; // Um
                const std::complex<double> right = result[i + half] * factor; // Wm * Vm
                // операция бабочки
                result[i] = left + right;
                result[i + half] = left - right;
            }
        }
    }
}
