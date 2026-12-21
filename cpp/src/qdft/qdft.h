/**
 * Copyright (c) 2023 Juergen Hock
 *
 * SPDX-License-Identifier: MIT
 *
 * Constant-Q Sliding DFT implementation according to [1], [2], and [3].
 *
 * [1] Russell Bradford and Richard Dobson and John ffitch
 *     Sliding with a Constant Q
 *     International Conference on Digital Audio Effects (2008)
 *     https://www.dafx.de/paper-archive/2008/papers/dafx08_63.pdf
 *
 * [2] Benjamin Blankertz
 *     The Constant Q Transform
 *     https://doc.ml.tu-berlin.de/bbci/material/publications/Bla_constQ.pdf
 *
 * [3] Christian Schörkhuber and Anssi Klapuri and Nicki Holighaus and Monika Dörfler
 *     A Matlab Toolbox for Efficient Perfect Reconstruction
 *     Time-Frequency Transforms with Log-Frequency Resolution
 *     http://www.aes.org/e-lib/browse.cfm?elib=17112
 *
 * Source: https://github.com/jurihock/qdft
 **/

#pragma once

#include <algorithm>
#include <cassert>
#include <cmath>
#include <complex>
#include <cstdlib>
#include <map>
#include <optional>
#include <utility>
#include <vector>

namespace qdft
{
  template <typename T = float, typename F = double>
  class QDFT
  {

  public:

    QDFT(const double samplerate,
         const std::pair<double, double> bandwidth,
         const double resolution = 24,
         const double quality = 0,
         const double latency = 0,
         const std::optional<std::pair<double, double>> window = std::make_pair(+0.5,-0.5))
    {
      config.samplerate = samplerate;
      config.bandwidth = bandwidth;
      config.resolution = resolution;
      config.quality = quality;
      config.latency = latency;
      config.window = window;
      config.size = static_cast<size_t>(std::ceil(resolution * std::log2(bandwidth.second / bandwidth.first)));

      data.frequencies.resize(config.size);
      data.qualities.resize(config.size);
      data.latencies.resize(config.size);
      data.periods.resize(config.size);
      data.offsets.resize(config.size);
      data.left_indices.resize(config.size);
      data.weights.resize(config.size);

      const double alpha = std::pow(2.0, 1.0 / config.resolution) - 1.0;
      const double beta = (config.quality < 0) ? (alpha * 24.7 / 0.108) : config.quality;

      for (size_t i = 0; i < config.size; ++i)
      {
        const double frequency = config.bandwidth.first * std::pow(2.0, i / config.resolution);

        data.frequencies[i] = frequency;

        const double quality = frequency / (alpha * frequency + beta);

        data.qualities[i] = quality;

        const double period = std::ceil(quality * config.samplerate / frequency);

        data.periods[i] = static_cast<size_t>(period);

        const double offset = std::ceil((data.periods.front() - period)
          * std::clamp(config.latency * 0.5 + 0.5, 0.0, 1.0));

        data.offsets[i] = static_cast<size_t>(offset);
        data.left_indices[i] = data.offsets[i] + data.periods[i];

        const double latency = (data.periods.front() - offset) / config.samplerate;

        data.latencies[i] = latency;

        const double weight = 1.0 / period;

        data.weights[i] = static_cast<F>(weight);
      }

      data.fiddles.resize(config.size * 6, F(0));
      data.twiddles.resize(config.size * 6, F(0));
      data.outputs.resize(config.size * 6, F(0));
      data.twiddles_center_re.resize(config.size, F(0));
      data.twiddles_center_im.resize(config.size, F(0));

      const double pi = std::acos<double>(-1);

      const size_t tiled_size = config.size & ~size_t(3);

      for (const int k : { -1, 0, +1 })
      {
        const size_t s = static_cast<size_t>(k + 1);

        for (size_t i = 0; i < tiled_size; i += 4)
        {
          const size_t base = i * 6 + s * 8;

          for (size_t l = 0; l < 4; ++l)
          {
            const size_t bin = i + l;
            const std::complex<F> fiddle = std::polar(F(1), static_cast<F>(-2 * pi * (data.qualities[bin] + k)));
            const std::complex<F> twiddle = std::polar(F(1), static_cast<F>(+2 * pi * (data.qualities[bin] + k) / data.periods[bin]));

            data.fiddles[base + l] = fiddle.real();
            data.fiddles[base + 4 + l] = fiddle.imag();
            data.twiddles[base + l] = twiddle.real();
            data.twiddles[base + 4 + l] = twiddle.imag();

            if (k == 0)
            {
              data.twiddles_center_re[bin] = twiddle.real();
              data.twiddles_center_im[bin] = twiddle.imag();
            }
          }
        }

        for (size_t i = tiled_size; i < config.size; ++i)
        {
          const size_t base = i * 6 + s * 2;
          const std::complex<F> fiddle = std::polar(F(1), static_cast<F>(-2 * pi * (data.qualities[i] + k)));
          const std::complex<F> twiddle = std::polar(F(1), static_cast<F>(+2 * pi * (data.qualities[i] + k) / data.periods[i]));

          data.fiddles[base] = fiddle.real();
          data.fiddles[base + 1] = fiddle.imag();
          data.twiddles[base] = twiddle.real();
          data.twiddles[base + 1] = twiddle.imag();

          if (k == 0)
          {
            data.twiddles_center_re[i] = twiddle.real();
            data.twiddles_center_im[i] = twiddle.imag();
          }
        }
      }

      data.input_length = (config.size > 0) ? (data.periods.front() + 1) : 1;
      data.input_head = 0;
      data.inputs.resize(data.input_length * 2, F(0));

      #ifndef NDEBUG
      for (size_t i = 0; i < config.size; ++i)
      {
        assert(data.offsets[i] < data.input_length);
        assert(data.left_indices[i] < data.input_length);
      }
      #endif
    }

    size_t size() const
    {
      return config.size;
    }

    double samplerate() const
    {
      return config.samplerate;
    }

    const std::pair<double, double>& bandwidth() const
    {
      return config.bandwidth;
    }

    double resolution() const
    {
      return config.resolution;
    }

    double quality() const
    {
      return config.quality;
    }

    double latency() const
    {
      return config.latency;
    }

    const std::optional<std::pair<double, double>>& window() const
    {
      return config.window;
    }

    const std::vector<double>& frequencies() const
    {
      return data.frequencies;
    }

    const std::vector<double>& qualities() const
    {
      return data.qualities;
    }

    const std::vector<double>& latencies() const
    {
      return data.latencies;
    }

    void qdft(const T sample, std::complex<F>* const dft)
    {
      qdft(1, &sample, dft);
    }

    void qdft(const size_t nsamples, const T* samples, std::complex<F>* const dfts)
    {
      const size_t size = config.size;
      const size_t tiled_size = size & ~size_t(3);
      const size_t input_length = data.input_length;
      size_t head = data.input_head;

      F* const inputs = data.inputs.data();
      const size_t* const left_indices = data.left_indices.data();
      const size_t* const right_indices = data.offsets.data();
      const F* const weights = data.weights.data();
      const F* const fiddles = data.fiddles.data();
      const F* const twiddles = data.twiddles.data();
      F* const outputs = data.outputs.data();

      if (config.window)
      {
        const std::pair<double, double> w = config.window.value();
        const F a = static_cast<F>(w.first);
        const F b = static_cast<F>(w.second / 2);

        for (size_t n = 0; n < nsamples; ++n)
        {
          const F sample = static_cast<F>(samples[n]);
          inputs[head] = sample;
          inputs[head + input_length] = sample;
          if (++head == input_length)
          {
            head = 0;
          }

          const F* const window_inputs = inputs + head;
          F* const dft_raw = reinterpret_cast<F*>(dfts + n * size);

          for (size_t i = 0; i < tiled_size; i += 4)
          {
            const F left[4] = {
              window_inputs[left_indices[i + 0]],
              window_inputs[left_indices[i + 1]],
              window_inputs[left_indices[i + 2]],
              window_inputs[left_indices[i + 3]]
            };
            const F right[4] = {
              window_inputs[right_indices[i + 0]],
              window_inputs[right_indices[i + 1]],
              window_inputs[right_indices[i + 2]],
              window_inputs[right_indices[i + 3]]
            };
            const F wt[4] = {
              weights[i + 0],
              weights[i + 1],
              weights[i + 2],
              weights[i + 3]
            };

            const F* const f = fiddles + i * 6;
            const F* const t = twiddles + i * 6;
            F* const o = outputs + i * 6;

            F o0r[4], o0i[4], o1r[4], o1i[4], o2r[4], o2i[4];
            step_subband4(left, right, wt, f + 0,  t + 0,  o + 0,  o0r, o0i);
            step_subband4(left, right, wt, f + 8,  t + 8,  o + 8,  o1r, o1i);
            step_subband4(left, right, wt, f + 16, t + 16, o + 16, o2r, o2i);

            for (size_t l = 0; l < 4; ++l)
            {
              dft_raw[2 * (i + l)] = o1r[l] * a + (o0r[l] + o2r[l]) * b;
              dft_raw[2 * (i + l) + 1] = o1i[l] * a + (o0i[l] + o2i[l]) * b;
            }
          }

          for (size_t i = tiled_size; i < size; ++i)
          {
            const F left = window_inputs[left_indices[i]];
            const F right = window_inputs[right_indices[i]];
            const F weight = weights[i];
            const F* const f = fiddles + i * 6;
            const F* const t = twiddles + i * 6;
            F* const o = outputs + i * 6;

            const F d0r = (f[0] * left - right) * weight;
            const F d0i = (f[1] * left) * weight;
            const F s0r = o[0] + d0r;
            const F s0i = o[1] + d0i;
            const F o0r = t[0] * s0r - t[1] * s0i;
            const F o0i = t[0] * s0i + t[1] * s0r;
            o[0] = o0r;
            o[1] = o0i;

            const F d1r = (f[2] * left - right) * weight;
            const F d1i = (f[3] * left) * weight;
            const F s1r = o[2] + d1r;
            const F s1i = o[3] + d1i;
            const F o1r = t[2] * s1r - t[3] * s1i;
            const F o1i = t[2] * s1i + t[3] * s1r;
            o[2] = o1r;
            o[3] = o1i;

            const F d2r = (f[4] * left - right) * weight;
            const F d2i = (f[5] * left) * weight;
            const F s2r = o[4] + d2r;
            const F s2i = o[5] + d2i;
            const F o2r = t[4] * s2r - t[5] * s2i;
            const F o2i = t[4] * s2i + t[5] * s2r;
            o[4] = o2r;
            o[5] = o2i;

            dft_raw[2 * i] = o1r * a + (o0r + o2r) * b;
            dft_raw[2 * i + 1] = o1i * a + (o0i + o2i) * b;
          }
        }
      }
      else
      {
        for (size_t n = 0; n < nsamples; ++n)
        {
          const F sample = static_cast<F>(samples[n]);
          inputs[head] = sample;
          inputs[head + input_length] = sample;
          if (++head == input_length)
          {
            head = 0;
          }

          const F* const window_inputs = inputs + head;
          F* const dft_raw = reinterpret_cast<F*>(dfts + n * size);

          for (size_t i = 0; i < tiled_size; i += 4)
          {
            const F left[4] = {
              window_inputs[left_indices[i + 0]],
              window_inputs[left_indices[i + 1]],
              window_inputs[left_indices[i + 2]],
              window_inputs[left_indices[i + 3]]
            };
            const F right[4] = {
              window_inputs[right_indices[i + 0]],
              window_inputs[right_indices[i + 1]],
              window_inputs[right_indices[i + 2]],
              window_inputs[right_indices[i + 3]]
            };
            const F wt[4] = {
              weights[i + 0],
              weights[i + 1],
              weights[i + 2],
              weights[i + 3]
            };

            const F* const f = fiddles + i * 6 + 8;
            const F* const t = twiddles + i * 6 + 8;
            F* const o = outputs + i * 6 + 8;

            F o1r[4], o1i[4];
            step_subband4(left, right, wt, f, t, o, o1r, o1i);

            for (size_t l = 0; l < 4; ++l)
            {
              dft_raw[2 * (i + l)] = o1r[l];
              dft_raw[2 * (i + l) + 1] = o1i[l];
            }
          }

          for (size_t i = tiled_size; i < size; ++i)
          {
            const F left = window_inputs[left_indices[i]];
            const F right = window_inputs[right_indices[i]];
            const F weight = weights[i];
            const F* const f = fiddles + i * 6 + 2;
            const F* const t = twiddles + i * 6 + 2;
            F* const o = outputs + i * 6 + 2;

            const F d1r = (f[0] * left - right) * weight;
            const F d1i = (f[1] * left) * weight;
            const F s1r = o[0] + d1r;
            const F s1i = o[1] + d1i;
            const F o1r = t[0] * s1r - t[1] * s1i;
            const F o1i = t[0] * s1i + t[1] * s1r;
            o[0] = o1r;
            o[1] = o1i;

            dft_raw[2 * i] = o1r;
            dft_raw[2 * i + 1] = o1i;
          }
        }
      }

      data.input_head = head;
    }

    T iqdft(const std::complex<F>* dft)
    {
      const size_t size = config.size;
      const F* const tw_re = data.twiddles_center_re.data();
      const F* const tw_im = data.twiddles_center_im.data();
      const F* const dft_raw = reinterpret_cast<const F*>(dft);

      F sample = F(0);

      for (size_t i = 0; i < size; ++i)
      {
        sample += dft_raw[2 * i] * tw_re[i] - dft_raw[2 * i + 1] * tw_im[i];
      }

      return static_cast<T>(sample);
    }

    void iqdft(const size_t nsamples, const std::complex<F>* dfts, T* const samples)
    {
      const size_t size = config.size;
      const F* const tw_re = data.twiddles_center_re.data();
      const F* const tw_im = data.twiddles_center_im.data();

      size_t n = 0;

      for (; n + 4 <= nsamples; n += 4)
      {
        const F* const d0 = reinterpret_cast<const F*>(dfts + (n + 0) * size);
        const F* const d1 = reinterpret_cast<const F*>(dfts + (n + 1) * size);
        const F* const d2 = reinterpret_cast<const F*>(dfts + (n + 2) * size);
        const F* const d3 = reinterpret_cast<const F*>(dfts + (n + 3) * size);

        F s0 = F(0);
        F s1 = F(0);
        F s2 = F(0);
        F s3 = F(0);

        for (size_t i = 0; i < size; ++i)
        {
          const F tr = tw_re[i];
          const F ti = tw_im[i];

          s0 += d0[2 * i] * tr - d0[2 * i + 1] * ti;
          s1 += d1[2 * i] * tr - d1[2 * i + 1] * ti;
          s2 += d2[2 * i] * tr - d2[2 * i + 1] * ti;
          s3 += d3[2 * i] * tr - d3[2 * i + 1] * ti;
        }

        samples[n + 0] = static_cast<T>(s0);
        samples[n + 1] = static_cast<T>(s1);
        samples[n + 2] = static_cast<T>(s2);
        samples[n + 3] = static_cast<T>(s3);
      }

      for (; n < nsamples; ++n)
      {
        samples[n] = iqdft(dfts + n * size);
      }
    }

  private:

    static inline void step_subband4(
      const F left[4],
      const F right[4],
      const F wt[4],
      const F* const f,
      const F* const t,
      F* const o,
      F out_re[4],
      F out_im[4])
    {
      for (size_t l = 0; l < 4; ++l)
      {
        const F dr = (f[l] * left[l] - right[l]) * wt[l];
        const F di = (f[4 + l] * left[l]) * wt[l];
        const F sr = o[l] + dr;
        const F si = o[4 + l] + di;
        out_re[l] = t[l] * sr - t[4 + l] * si;
        out_im[l] = t[l] * si + t[4 + l] * sr;
      }

      for (size_t l = 0; l < 4; ++l)
      {
        o[l] = out_re[l];
        o[4 + l] = out_im[l];
      }
    }

    struct qdft_config_t
    {
      double samplerate;
      std::pair<double, double> bandwidth;
      double resolution;
      double quality;
      double latency;
      std::optional<std::pair<double, double>> window;
      size_t size;
    };

    qdft_config_t config;

    struct qdft_data_t
    {
      std::vector<double> frequencies;
      std::vector<double> qualities;
      std::vector<double> latencies;
      std::vector<size_t> periods;
      std::vector<size_t> offsets;
      std::vector<size_t> left_indices;
      std::vector<F> weights;

      std::vector<F> fiddles;
      std::vector<F> twiddles;
      std::vector<F> outputs;
      std::vector<F> twiddles_center_re;
      std::vector<F> twiddles_center_im;

      std::vector<F> inputs;
      size_t input_length;
      size_t input_head;
    };

    qdft_data_t data;

  };
}
