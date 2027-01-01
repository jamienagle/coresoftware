// Tell emacs that this is a C++ source
//  -*- C++ -*-.
#ifndef EPD_EPDRECO_H
#define EPD_EPDRECO_H

//===========================================================
/// \author Ejiro Umaka
//===========================================================

// EpdReco = CaloTowerCalib for the sEPD + the sEPD geometry node.
// The calibration step (TOWERS_SEPD -> TOWERINFO_CALIB_SEPD) is done entirely by CaloTowerCalib:
//   energy (nMIP) = ADC * constant, constant = 1/MPV per tower,
//   CDB domain SEPD_calib_ADC_to_ETower (field SEPD_calib_ADC_to_ETower), keyed by the tower key,
//   fallback SEPD_calib_ADC_to_ETower_default, set_directURL(), set_doAbortNoEnergyCalib(),
//   raw status bits copied, constant 0 -> isNoCalib.
// No time calibration and no ZS cross calibration for the sEPD.
// Bad towers (isHot) come from CaloTowerStatus (SEPD), which must run before EpdReco.
// On top of CaloTowerCalib:
//   - a tower whose constant is missing from the payload, not finite or negative (seen as a non-finite energy, or
//     raw and energy of opposite sign, for a finite raw amplitude) gets energy 0 and isNoCalib, like a constant
//     of 0, for the rest of the run;
//   - TOWERS_SEPD must be able to hold status bits (not TowerInfoContainerv1, CaloTowerBuilder's default
//     kPRDFTowerv1), because the calibrated towers are a copy of it; otherwise the run is aborted;
//   - optional light-leak correction of the calibrated energies (set_leak_correction, off by default).

#include "SepdLeakCorrection.h"

#include <caloreco/CaloTowerCalib.h>

#include <array>
#include <string>  // for string

class PHCompositeNode;
class TowerInfoContainer;

class EpdReco : public CaloTowerCalib
{
 public:
  explicit EpdReco(const std::string &name = "EpdReco");
  int InitRun(PHCompositeNode *topNode) override;
  int process_event(PHCompositeNode *topNode) override;

  // same as CaloTowerCalib's, and EpdReco keeps the node names (call them on the EpdReco)
  void set_inputNodePrefix(const std::string &name)
  {
    m_rawNodeName = name + m_Detector;
    CaloTowerCalib::set_inputNodePrefix(name);
  }
  void set_outputNodePrefix(const std::string &name)
  {
    m_calibNodeName = name + m_Detector;
    CaloTowerCalib::set_outputNodePrefix(name);
  }

  // Light-leak correction (see SepdLeakCorrection.h), off by default. The coefficients come from the CDB domain
  // SEPD_LEAKCORR (single float values sepd_leak_kring, sepd_leak_kphi); a run without this payload stays uncorrected.
  // Towers with isHot or isNoCalib, or with a non-finite energy, do not feed the correction and keep their value.
  // isHot needs CaloTowerStatus (SEPD) before EpdReco: without it, bad towers feed the correction like good ones.
  void set_leak_correction(bool b) { m_doLeakCorrection = b; }
  // for tests only: use these coefficients instead of the CDB payload
  void set_leak_coefficients(double kring, double kphi)
  {
    m_leakOverride = true;
    m_kringOverride = kring;
    m_kphiOverride = kphi;
  }

 private:
  void InitLeakCorrection();
  void CorrectLeak(TowerInfoContainer *calibtowers) const;
  int FillGeometry(PHCompositeNode *topNode);
  float GetTilePhi(int thisphi);
  float GetTilePhi0(int thisphi0);
  static float GetTileR(int thisr);
  static float GetTileZ(int thisz);
  void FillTilePhiArray();
  void FillTilePhi0Array();

  std::string m_Detector{"SEPD"};
  std::string m_rawNodeName{"TOWERS_SEPD"};
  std::string m_calibNodeName{"TOWERINFO_CALIB_SEPD"};
  std::array<bool, 744> m_badConst{};  // channels with a non-finite or negative constant, this run

  bool m_doLeakCorrection{false};
  bool m_leakOverride{false};
  bool m_leakActive{false};  // this run
  double m_kringOverride{0};
  double m_kphiOverride{0};
  std::string m_leakCalibName{"SEPD_LEAKCORR"};
  SepdLeakCorrection m_leak;

  std::array<float, 24> tilephi{};
  std::array<float, 12> tilephi0{};
};

#endif  // EPD_EPDRECO_H
