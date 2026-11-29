
from setuptools import setup
from setuptools.dist import Distribution
from wheel.bdist_wheel import bdist_wheel


class BinaryDistribution(Distribution):
    """Mark the package as containing platform-specific binaries."""

    def has_ext_modules(self):
        return True


class PlatformWheel(bdist_wheel):
    """Generate platform-specific wheels usable across Python 3 versions."""

    def get_tag(self):
        _, _, platform_tag = super().get_tag()
        return "py3", "none", platform_tag


setup(
    distclass=BinaryDistribution,
    cmdclass={"bdist_wheel": PlatformWheel},
)
