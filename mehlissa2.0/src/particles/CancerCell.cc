/*
 * Copyright (c) 2025 Universität zu Lübeck [WENDT] and Technische Universität Berlin [DEBUS]
 * This program is free software; you can redistribute it and/or modify
 * it under the terms of the GNU General Public License version 2 as
 * published by the Free Software Foundation;
 *
 * This program is distributed in the hope that it will be useful,
 * but WITHOUT ANY WARRANTY; without even the implied warranty of
 * MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
 * GNU General Public License for more details.
 *
 * You should have received a copy of the GNU General Public License
 * along with this program; if not, write to the Free Software
 * Foundation, Inc., 59 Temple Place, Suite 330, Boston, MA  02111-1307 USA
 *
 * Author: Regine Wendt <regine.wendt@uni-luebeck.de>
 * Author: Lisa Y. Debus <debus@ccs-labs.org>
 */

#include "CancerCell.h"


//fin todo: make use of it!! make 3 different types
namespace particles {

CancerCell::CancerCell() {
    //printf("Creating CancerCell blub\n");
    particleType = CancerCellType;
    double default_nanobot_size = 0.000004702; // 47.02 nm
    m_length = 0.0011500; // 11.5 mum
    m_width = 0.0011500;  // 11.5 mum
    m_delay = 1;
    m_got_detected = 0;
    m_detectionRadius = 0.0000001;
    m_mitosisTime = 3456000;
    m_mitosisCounter = m_mitosisTime;
    
    // Initialize growth model parameters (default values)
    m_kg = 2.0;
    m_d = 0.01;
    m_tumorSize = 5.0;
}

CancerCell::~CancerCell() {}

bool CancerCell::MustBeDeleted() { return m_got_detected > 0; }

void CancerCell::SetDelay(double value) {}

// Model 2: Linear growth with first-order shrinkage
void CancerCell::SetGrowthParameters(double kg, double d, double initialSize) {
    m_kg = kg;
    m_d = d;
    m_tumorSize = initialSize;
}

double CancerCell::GetTumorSize() const {
    return m_tumorSize;
}

// Calculate injection rate: dT/dt = kg - d*T
double CancerCell::CalculateInjectionRate(double currentTime) {
    // For linear model: dT/dt = kg - d*T
    double dTdt = m_kg - (m_d * m_tumorSize);
    return (dTdt > 0) ? dTdt : 0.0; // No negative injection rates
}
} // namespace particles
