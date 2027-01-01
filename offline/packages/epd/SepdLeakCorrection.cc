#include "SepdLeakCorrection.h"

#include <cmath>
#include <utility>  // for std::swap

bool SepdLeakCorrection::set_coefficients(double kring, double kphi)
{
  m_kring = kring;
  m_kphi = kphi;
  for (auto &row : m_k)
  {
    row.fill(0);
  }
  for (int r = 1; r <= 15; ++r)
  {
    for (int c = 0; c < 2; ++c)
    {
      const int i = index(r, c);
      m_k[i][index(r, 1 - c)] = kphi;
      for (int rr = r - 1; rr <= r + 1; rr += 2)
      {
        if (rr < 0 || rr > 15)
        {
          continue;
        }
        const int j = index(rr, c);
        m_k[i][j] = kring;
        m_k[j][i] = kring;
      }
    }
  }
  m_valid = invert();
  return m_valid;
}

bool SepdLeakCorrection::invert()
{
  // Gauss-Jordan with partial pivoting on (1 + K)
  constexpr int N = kTilesPerSector;
  std::array<std::array<double, 2 * N>, N> a{};
  for (int i = 0; i < N; ++i)
  {
    for (int j = 0; j < N; ++j)
    {
      a[i][j] = m_k[i][j] + (i == j ? 1. : 0.);
      a[i][N + j] = (i == j ? 1. : 0.);
    }
  }
  for (int c = 0; c < N; ++c)
  {
    int p = c;
    for (int r = c + 1; r < N; ++r)
    {
      if (std::fabs(a[r][c]) > std::fabs(a[p][c]))
      {
        p = r;
      }
    }
    if (std::fabs(a[p][c]) < 1e-12)
    {
      return false;
    }
    if (p != c)
    {
      std::swap(a[p], a[c]);
    }
    const double d = a[c][c];
    for (int j = 0; j < 2 * N; ++j)
    {
      a[c][j] /= d;
    }
    for (int r = 0; r < N; ++r)
    {
      if (r == c)
      {
        continue;
      }
      const double f = a[r][c];
      if (f == 0)
      {
        continue;
      }
      for (int j = 0; j < 2 * N; ++j)
      {
        a[r][j] -= f * a[c][j];
      }
    }
  }
  for (int i = 0; i < N; ++i)
  {
    for (int j = 0; j < N; ++j)
    {
      m_inv[i][j] = a[i][N + j];
    }
  }
  return true;
}

void SepdLeakCorrection::apply(const std::array<std::array<double, kTilesPerSector>, kTilesPerSector> &mat, std::array<double, kChannels> &e) const
{
  std::array<double, kTilesPerSector> in{};
  for (int s = 0; s < kSectors; ++s)
  {
    const int off = s * kTilesPerSector;
    for (int i = 0; i < kTilesPerSector; ++i)
    {
      in[i] = e[off + i];
    }
    for (int i = 0; i < kTilesPerSector; ++i)
    {
      double v = 0;
      for (int j = 0; j < kTilesPerSector; ++j)
      {
        v += mat[i][j] * in[j];
      }
      e[off + i] = v;
    }
  }
}

void SepdLeakCorrection::correct(std::array<double, kChannels> &e) const
{
  if (m_valid)
  {
    apply(m_inv, e);
  }
}

void SepdLeakCorrection::leak(std::array<double, kChannels> &e) const
{
  // measured = (1 + K) true
  std::array<std::array<double, kTilesPerSector>, kTilesPerSector> one_plus_k = m_k;
  for (int i = 0; i < kTilesPerSector; ++i)
  {
    one_plus_k[i][i] += 1.;
  }
  apply(one_plus_k, e);
}
