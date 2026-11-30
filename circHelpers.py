import math
### File with helpers for circular drawings 

def _getArrowStart(circle, rotation, rotation_adj, isRC, ORF_width):
    if (isRC): rotation_adj = -rotation_adj
    center_x = circle[0] + (circle[2] - circle[0]) / 2
    center_y = circle[1] + (circle[3] - circle[1]) / 2
    radius = (circle[2] - circle[0] - ORF_width * 2) / 2

    rotationRAD = math.radians(rotation - rotation_adj)
    newX = center_x + radius * math.cos(rotationRAD)
    newY = center_y + radius * math.sin(rotationRAD)
    newXY = (newX, newY, ORF_width * 2)

    return newXY

def _getEndXY(circle, rotation, size, ORF_width):
    center_x = circle[0] + (circle[2] - circle[0]) / 2
    center_y = circle[1] + (circle[3] - circle[1]) / 2
    radius = (circle[2] - circle[0] - ORF_width * 2) / 2

    rotationRAD = math.radians(rotation)
    newX = center_x + radius * math.cos(rotationRAD)
    newY = center_y + radius * math.sin(rotationRAD)
    newXY = (newX, newY, newX + size, newY + size)

    return newXY

def _getArrowArcAdj(circle, ORF_width):
    radius = (circle[2] - circle[0] - ORF_width * 2) / 2
    rot_adj = (ORF_width * 360) / (math.pi * radius)
    return rot_adj


def _getTextlineCoord(txtpoint, seg_y_end, seg_y_start, angle, padding_text):
    final_y = 0
    final_angle = angle
    if (angle >= 180):
        final_y = seg_y_start - padding_text
        final_angle = math.radians(115)
    else:
        final_y = seg_y_end + padding_text
        final_angle = math.radians(115)

    start_x = txtpoint[0] + (txtpoint[2] - txtpoint[0]) / 2
    start_y = txtpoint[1] + (txtpoint[3] - txtpoint[1]) / 2
    radius = (final_y - start_y) / 2
    new_x = start_x + radius * math.cos(final_angle)
    new_y = start_y + radius * math.sin(final_angle)

    newCoord = [(start_x, start_y), (new_x, final_y)]

    return newCoord