#pragma once

#include <complex>
#include <vector>

const double pi = 3.14159265358979323846;

void DFT(const std::vector<std::complex<double>>& data, std::vector<std::complex<double>>& result);
void IDFT(const std::vector<std::complex<double>>& data, std::vector<std::complex<double>>& result);
void FFT(const std::vector<std::complex<double>>& data, std::vector<std::complex<double>>& result);
void IFFT(const std::vector<std::complex<double>>& data, std::vector<std::complex<double>>& result);
