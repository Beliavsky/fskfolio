!> Translation of skfolio/descriptor/__init__.py: all the descriptors (the fundamental,
!> market and risk families and the base types) through one module.
module skf_descriptors
use skf_descriptor_base, only: base_descriptor, named_descriptor, passthrough
use skf_descriptors_fundamental
use skf_descriptors_market
use skf_descriptors_risk
implicit none
public
end module skf_descriptors
