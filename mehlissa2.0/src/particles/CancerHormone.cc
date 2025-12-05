#include "CancerHormone.h"

namespace particles {

CancerHormone::CancerHormone() {
    //printf("Creating Tumor DNA\n");
    particleType = CancerHormoneType;
    double default_nanobot_size = 0.000004700; // 47.02 nm
    m_length = 0.0011700; // 11.5 mum
    m_width = 0.0011600;  // 11.5 mumx
    m_delay = 1.1;
    // DNA not detectable by CarTCells and TCells
    // m_got_detected = 0; 
    m_detectionRadius = 0.0000001;
    // No need for mitosis, since it is not a cell
}
CancerHormone::~CancerHormone() {}

bool CancerHormone::MustBeDeleted() { return m_got_detected > 0; }

void CancerHormone::SetDelay(double value) {}
}