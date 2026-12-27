"""The person: what changes the dose from one crew member to another."""
from dataclasses import dataclass

# Total weighted equivalent dose rates at 10 km for the female and male reference bodies, and their mean, the effective dose rate
# (µSv/h; Roy, Sarkar and Lee 2021, https://arxiv.org/abs/2112.07911, abstract).
femaleDoseRate, maleDoseRate, sexAveragedDoseRate = 5.72, 5.20, 5.46
sexFactors = {"female": femaleDoseRate / sexAveragedDoseRate, "male": maleDoseRate / sexAveragedDoseRate}


@dataclass(frozen=True)
class Pilot:
    """A crew member. sex is 'female', 'male' or None; it only gives a second, sex-specific estimate. pregnant selects the dose limit
    of the unborn child in the report. Height and weight are not inputs, because no published result gives their effect in the
    cosmic-ray field of a flight (docs/MANUAL.md, section 'The person')."""
    sex: str | None = None
    pregnant: bool = False

    def __post_init__(self):
        if self.sex not in (None, "female", "male"):
            raise ValueError("sex must be 'female', 'male' or left out")

    @property
    def sexFactor(self):
        """Ratio of the sex-specific dose to the effective dose (dimensionless), or None when the sex is not given."""
        return sexFactors.get(self.sex)
