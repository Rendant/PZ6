#include "Fourier.h"

#include <algorithm>

void IDFT(const std::vector<std::complex<double>>& data, std::vector<std::complex<double>>& result)
{

	const size_t N = data.size();
    result.resize(N);

	const double invN = 1.0 / N;

	// Благодаря свойству симмметрии ДПФ можно посчитать обратное преобразование с помощью смены порядка элементов
	result[0] = data[0] * invN;

    for (size_t i = 1; i < N; ++i) {
		result[i] = data[i] * invN;
    }
}
