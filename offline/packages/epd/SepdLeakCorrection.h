// Tell emacs that this is a C++ source
//  -*- C++ -*-.
#ifndef EPD_SEPDLEAKCORRECTION_H
#define EPD_SEPDLEAKCORRECTION_H

//===========================================================
/// Removes the light leak between neighboring tiles of one sEPD sector.
///
/// Model: measured = true + a fixed fraction of the true signal of the in-sector neighbors,
///   m = (1 + K) t,   so   t = (1 + K)^-1 m.
/// K is one 31 x 31 matrix, the same for all 24 sectors:
///   K_ij = k_ring if tiles i and j are neighbors in ring (same phi column; ring 0 touches both ring-1 tiles),
///   K_ij = k_phi  if they are the two tiles of one ring in the sector,
///   K_ij = 0      otherwise. Nothing crosses a sector edge.
/// The inverse is computed once in set_coefficients(); correct() is 24 matrix-vector products.
///
/// Channel order is the TowerInfoContainer sEPD channel index (0..743): blocks of 31 channels per sector
/// (arm 0 sectors 0-11, then arm 1), inside a block index 0 is ring 0, then rings 1..15 with two tiles each
/// (index 1 + 2 (ring - 1) + column). Checked against TowerInfoDefs::encode_epd for all 744 channels.
///
/// The correction is linear: apply it to calibrated energies (MIP units). Give 0 for bad tiles.
/// Corrected values can be slightly negative; keep them in sums, do not clip.
//===========================================================

#include <array>

class SepdLeakCorrection
{
 public:
  static constexpr int kTilesPerSector = 31;
  static constexpr int kSectors = 24;
  static constexpr int kChannels = kTilesPerSector * kSectors;

  SepdLeakCorrection() = default;
  SepdLeakCorrection(double kring, double kphi) { set_coefficients(kring, kphi); }

  /// builds K and its inverse; returns false (and leaves the correction off) if 1 + K is singular
  bool set_coefficients(double kring, double kphi);

  double kring() const { return m_kring; }
  double kphi() const { return m_kphi; }
  bool valid() const { return m_valid; }

  /// all 744 channels, in place
  void correct(std::array<double, kChannels> &e) const;

  /// the forward model (true -> measured), for tests
  void leak(std::array<double, kChannels> &e) const;

  static int index(int ring, int column) { return ring == 0 ? 0 : 1 + 2 * (ring - 1) + column; }

  double K(int i, int j) const { return m_k[i][j]; }
  double Inv(int i, int j) const { return m_inv[i][j]; }

 private:
  bool invert();
  void apply(const std::array<std::array<double, kTilesPerSector>, kTilesPerSector> &mat, std::array<double, kChannels> &e) const;

  double m_kring{0};
  double m_kphi{0};
  bool m_valid{false};
  std::array<std::array<double, kTilesPerSector>, kTilesPerSector> m_k{};
  std::array<std::array<double, kTilesPerSector>, kTilesPerSector> m_inv{};
};

#endif  // EPD_SEPDLEAKCORRECTION_H
