//! Taken from hagelslag/src/points/ply.rs.

use std::fs::File;
use std::io::BufReader;
use std::path::Path;

use anyhow::{Context, Result};
use glam::Vec3;
use ply_rs::parser::Parser;
use ply_rs::ply::{Property, PropertyAccess};

/// Hagelslag leaflet points.
pub struct Leaflets {
    pub dimensions: Vec3,
    pub thickness: f32,
    pub points: Box<[Point]>,
}

#[derive(Default, Debug)]
pub struct Point {
    pub position: Vec3,
    pub normal: Vec3,
}

#[derive(Default, Debug)]
pub struct LeafletsBox(Vec3);

impl PropertyAccess for LeafletsBox {
    fn new() -> Self {
        Self::default()
    }

    fn set_property(&mut self, key: String, property: Property) {
        match (key.as_str(), property) {
            ("x", Property::Float(v)) => self.0.x = v,
            ("y", Property::Float(v)) => self.0.y = v,
            ("z", Property::Float(v)) => self.0.z = v,
            _ => {}
        }
    }
}

#[derive(Default, Debug)]
struct Float(f32);

impl PropertyAccess for Float {
    fn new() -> Self {
        Self::default()
    }

    fn set_property(&mut self, key: String, property: Property) {
        match (key.as_str(), property) {
            ("thickness", Property::Float(value)) => self.0 = value,
            _ => {}
        }
    }
}

impl PropertyAccess for Point {
    fn new() -> Self {
        Self::default()
    }

    fn set_property(&mut self, key: String, property: Property) {
        match (key.as_str(), property) {
            ("x", Property::Float(v)) => self.position.x = v,
            ("y", Property::Float(v)) => self.position.y = v,
            ("z", Property::Float(v)) => self.position.z = v,
            ("nx", Property::Float(v)) => self.normal.x = v,
            ("ny", Property::Float(v)) => self.normal.y = v,
            ("nz", Property::Float(v)) => self.normal.z = v,
            _ => {}
        }
    }
}

impl Leaflets {
    /// Read a lipid placement leaflet points file.
    ///
    /// These should be written exclusively by hagelslag-stipple. The order of
    /// elements is not flexible.
    pub fn from_ply(path: impl AsRef<Path>) -> Result<Self> {
        let file = File::open(path).with_context(|| format!("failed to open PLY file"))?;
        let mut r = BufReader::new(file);

        // Parse header.
        let h = Parser::<Point>::new()
            .read_header(&mut r)
            .context("failed to parse the header of PLY file")?;

        let &Float(thickness) = Parser::<Float>::new()
            .read_payload_for_element(&mut r, &h.elements["thickness"], &h)
            .context("failed to parse thickness in PLY file")?
            .first()
            .context("leaflet points file must contain a membrane thickness")?;
        // Deal with the target_area line. It's not relevant for us but we need to skip it manually (?).
        let _ =
            Parser::<Float>::new().read_payload_for_element(&mut r, &h.elements["target_area"], &h);

        let box_records = Parser::<LeafletsBox>::new()
            .read_payload_for_element(&mut r, &h.elements["box"], &h)
            .context("failed to parse box dimensions in PLY file")?;
        let &LeafletsBox(dimensions) =
            box_records.first().context("leaflet points file must contain box dimensions")?;

        // Parse vertices.
        let mut points = Parser::<Point>::new()
            .read_payload_for_element(&mut r, &h.elements["vertex"], &h)
            .context("failed to parse vertex data in PLY file")?
            .into_boxed_slice();
        // Move the points to the medial surface based on the thickness and
        // point normals.
        for point in &mut points {
            point.position -= point.normal.normalize() * thickness * 0.5;
        }

        if points.is_empty() {
            eprintln!("WARNING: Leaflet points file does not contain any vertices.")
        }

        {
            use eightyseven::reader::ReadGro;
            use eightyseven::writer::WriteGro;
            let debug = eightyseven::structure::Structure {
                title: format!("for solvation avoidance thickness of {thickness} nm"),
                atoms: points
                    .iter()
                    .enumerate()
                    .map(|(i, p)| {
                        eightyseven::structure::Structure::build_atom(
                            Some(i as u32 + 1),
                            Some("DUM".into()),
                            Some("DUM".into()),
                            Some(i as u32 + 1),
                            Some(p.position.to_array()),
                            None,
                        )
                    })
                    .collect(),
                boxvecs: eightyseven::structure::BoxVecs::Short(dimensions.to_array()),
            };
            debug.save_gro("debug_exclusion_sources.gro").unwrap();
        }

        Ok(Leaflets { dimensions, thickness, points })
    }
}
