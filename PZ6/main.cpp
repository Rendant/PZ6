#include "Fourier.h"

#include <algorithm>
#include <chrono>
#include <cmath>
#include <iomanip>
#include <iostream>

namespace {

// Постройка таблицы
void printSpectrum(const char* name, const std::vector<std::complex<double>>& samples, const std::vector<std::complex<double>>& spectrum)
{
    constexpr int width = 16;
    constexpr double tolerance = 1e-9;
    std::cout << '\n' << name << " спектр\n"
              << std::left << std::setw(7) << "m"
              << std::setw(width) << "Re z"
              << std::setw(width) << "Re z^"
              << std::setw(width) << "Im z^"
              << std::setw(width) << "Амплитуда"
              << "Фаза\n" << std::fixed << std::setprecision(6);

    for (std::size_t m = 0; m < spectrum.size(); ++m) {
        const std::complex<double> value = spectrum[m];
        const double amplitude = std::abs(value);
        if (amplitude <= tolerance) {
            continue;
        }

        const double imaginary = std::abs(value.imag()) < tolerance ? 0.0 : value.imag();

        std::cout << std::setw(7) << m
                  << std::setw(width) << samples[m].real()
                  << std::setw(width) << value.real()
                  << std::setw(width) << imaginary
                  << std::setw(width) << amplitude
                  << std::atan2(imaginary, value.real()) << '\n';
    }
    std::cout;
}
}

int main()
{
    setlocale(LC_ALL, "");

    // Параметры
    const int n = 11;
    const int N = pow(2, n);
    const double A = 2.49, B = 0.16;
    const int w1 = 3, w2 = 199;
    const double phase = pi / 4.0;
    std::vector<std::complex<double>> original(N), dft(N), fft(N), idft(N), ifft(N);

    for (int j = 0; j < N; ++j) {
        original[j] = A * std::cos(2.0 * pi * w1 * j / N + phase) + B * std::cos(2.0 * pi * w2 * j / N);
    }

    // Замеры времени
    using Clock = std::chrono::steady_clock;
    using Milliseconds = std::chrono::duration<double, std::milli>;
    const auto dftStart = Clock::now();
    DFT(original, dft);
    const auto dftEnd = Clock::now();
	const auto fftStart = Clock::now();
    FFT(original, fft);
    const auto fftEnd = Clock::now();

    printSpectrum("DFT", original, dft);
    printSpectrum("FFT", original, fft);

    // убираем шум
    dft[w2] = 0.0;
    dft[N - w2] = 0.0;
    fft[w2] = 0.0;
    fft[N - w2] = 0.0;

    printSpectrum("DFT", original, dft);
    printSpectrum("FFT", original, fft);


    IDFT(dft, idft);
    IFFT(fft, ifft);

    /*for (int j = 0; j < N/4; ++j) {
        original[j] = 0.0;
    }
    for (int j = N/4; j < N/2; ++j) {
        original[j] = A + B * std::cos(2.0 * pi * w2 * j / N);
    }
    for (int j = N/2; j < 3*N/4; ++j) {
        original[j] = 0;
    }
    for (int j = 3*N/4; j < N; ++j) {
        original[j] = A + B * std::cos(2.0 * pi * w2 * j / N);
    }

    FFT(original, fft);
    printSpectrum("FFT", original, fft);*/

    std::cout << "\nDFT: " << Milliseconds(dftEnd - dftStart).count() << " мс\n" << "FFT: " << Milliseconds(fftEnd - fftStart).count() << " мс\n";
}
