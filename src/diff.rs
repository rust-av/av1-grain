use anyhow::{Result, ensure};
use num_rational::Rational64;
use v_frame::{frame::Frame, pixel::Pixel};

use self::solver::{FlatBlockFinder, NoiseModel};
use crate::{GrainTableSegment, util::frame_into_u8};

mod solver;

const BLOCK_SIZE: usize = 32;
const BLOCK_SIZE_SQUARED: usize = BLOCK_SIZE * BLOCK_SIZE;

pub struct DiffGenerator {
    fps: Rational64,
    source_bit_depth: usize,
    denoised_bit_depth: usize,
    frame_count: usize,
    prev_timestamp: u64,
    flat_block_finder: FlatBlockFinder,
    noise_model: NoiseModel,
    grain_table: Vec<GrainTableSegment>,
}

impl DiffGenerator {
    #[must_use]
    #[inline]
    pub fn new(fps: Rational64, source_bit_depth: usize, denoised_bit_depth: usize) -> Self {
        Self {
            frame_count: 0,
            fps,
            flat_block_finder: FlatBlockFinder::new(),
            noise_model: NoiseModel::new(),
            grain_table: Vec::new(),
            prev_timestamp: 0,
            source_bit_depth,
            denoised_bit_depth,
        }
    }

    /// Processes the next frame and adds the results to the state of this
    /// `DiffGenerator`.
    ///
    /// # Errors
    /// - If the frames do not have the same resolution
    /// - If the frames do not have the same chroma subsampling
    #[inline]
    pub fn diff_frame<T: Pixel, U: Pixel>(
        &mut self,
        source: &Frame<T>,
        denoised: &Frame<U>,
    ) -> Result<()> {
        self.diff_frame_internal(
            &frame_into_u8(source, self.source_bit_depth),
            &frame_into_u8(denoised, self.denoised_bit_depth),
        )
    }

    /// Finalize the state of this `DiffGenerator` and return the resulting
    /// grain table segments.
    #[must_use]
    #[inline]
    pub fn finish(mut self) -> Vec<GrainTableSegment> {
        log::debug!("Updating final parameters");
        self.grain_table.push(
            self.noise_model
                .get_grain_parameters(self.prev_timestamp, i64::MAX as u64),
        );

        self.grain_table
    }

    fn diff_frame_internal(&mut self, source: &Frame<u8>, denoised: &Frame<u8>) -> Result<()> {
        verify_dimensions_match(source, denoised)?;

        let (flat_blocks, num_flat_blocks) = self.flat_block_finder.run(&source.y_plane);
        log::debug!("Num flat blocks: {num_flat_blocks}");

        log::debug!("Updating noise model");
        let status = self.noise_model.update(source, denoised, &flat_blocks);

        if status == NoiseStatus::DifferentType {
            let cur_timestamp = self.frame_count as u64 * 10_000_000u64 * *self.fps.denom() as u64
                / *self.fps.numer() as u64;
            log::debug!(
                "Updating parameters for times {} to {}",
                self.prev_timestamp,
                cur_timestamp
            );
            self.grain_table.push(
                self.noise_model
                    .get_grain_parameters(self.prev_timestamp, cur_timestamp),
            );
            self.noise_model.save_latest();
            self.prev_timestamp = cur_timestamp;
        }
        log::debug!("Noise model updated for frame {}", self.frame_count);
        self.frame_count += 1;

        Ok(())
    }
}

#[derive(Debug)]
enum NoiseStatus {
    Ok,
    DifferentType,
    #[allow(dead_code)]
    Error(anyhow::Error),
}

impl PartialEq for NoiseStatus {
    fn eq(&self, other: &Self) -> bool {
        match (self, other) {
            (&Self::Error(_), &Self::Error(_)) => true,
            _ => core::mem::discriminant(self) == core::mem::discriminant(other),
        }
    }
}

fn verify_dimensions_match(source: &Frame<u8>, denoised: &Frame<u8>) -> Result<()> {
    let res_1 = (source.y_plane.width(), source.y_plane.height());
    let res_2 = (denoised.y_plane.width(), denoised.y_plane.height());
    ensure!(
        res_1 == res_2,
        "Luma resolutions were not equal, {}x{} != {}x{}",
        res_1.0,
        res_1.1,
        res_2.0,
        res_2.1
    );

    let res_1 = (
        source.u_plane.as_ref().map(|p| p.width()),
        source.u_plane.as_ref().map(|p| p.height()),
    );
    let res_2 = (
        denoised.u_plane.as_ref().map(|p| p.width()),
        denoised.u_plane.as_ref().map(|p| p.height()),
    );
    ensure!(
        res_1 == res_2,
        "Chroma resolutions were not equal, {}x{} != {}x{}",
        res_1.0.unwrap_or(0),
        res_1.1.unwrap_or(0),
        res_2.0.unwrap_or(0),
        res_2.1.unwrap_or(0)
    );

    Ok(())
}

#[cfg(test)]
mod tests {
    use num_rational::Rational64;
    use v_frame::{chroma::ChromaSubsampling, frame::FrameBuilder};

    use super::DiffGenerator;

    #[test]
    fn diff_frame_handles_narrow_trailing_block_without_underflow() {
        let cases = [
            (33, 32, ChromaSubsampling::Monochrome),
            (34, 32, ChromaSubsampling::Monochrome),
            (34, 32, ChromaSubsampling::Yuv420),
            (34, 32, ChromaSubsampling::Yuv422),
            (33, 32, ChromaSubsampling::Yuv444),
        ];

        for (width, height, subsampling) in cases {
            let mut source = FrameBuilder::new(width, height, subsampling, 8)
                .build::<u8>()
                .expect("valid source frame");
            let mut denoised = FrameBuilder::new(width, height, subsampling, 8)
                .build::<u8>()
                .expect("valid denoised frame");
            source.y_plane.data_mut().fill(16);
            denoised.y_plane.data_mut().fill(16);

            let mut diff = DiffGenerator::new(Rational64::new(24, 1), 8, 8);
            diff.diff_frame(&source, &denoised)
                .expect("diff_frame should not fail on narrow trailing block");
        }
    }
}
