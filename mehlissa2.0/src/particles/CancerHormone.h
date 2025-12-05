#pragma once
#include "Particle.h"

namespace particles
{
    class CancerHormone : public Particle
    {
        private:
            double m_delay;     // factor for changed travelling  speed
            int m_got_detected; // counts up if particle was detected by nanobot
            double m_detectionRadius;
        public:
            CancerHormone();
            ~CancerHormone();
            // ggf. weitere Eigenschaften und Methoden

            /**
             * Return true if the CancerHormone was detected by a CarTCell and must be
             * destroyed
             */
            bool MustBeDeleted();

            /**
             * Setter method for the delay.
             * inherited from Parent but disabled for this class.
             * Only the delay calculated in the constructor is used.
             */
            void SetDelay(double value);
    };
} // namespace particles