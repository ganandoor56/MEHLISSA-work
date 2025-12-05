#include "TumorDNA.h"

namespace particles {

TumorDNA::TumorDNA() {
    //printf("Creating Tumor DNA\n");
    particleType = TumorDNAType;
    double default_nanobot_size = 0.000004600; // 47.02 nm
    m_length = 0.0011400; // 11.5 mum
    m_width = 0.0011400;  // 11.5 mumx
    m_delay = 1.1;
    // DNA not detectable by CarTCells and TCells
    // m_got_detected = 0; 
    m_detectionRadius = 0.0000001;
    // No need for mitosis, since it is not a cell
}
TumorDNA::~TumorDNA() {}

bool TumorDNA::MustBeDeleted() { return m_got_detected > 0; }

void TumorDNA::SetDelay(double value) {}
}